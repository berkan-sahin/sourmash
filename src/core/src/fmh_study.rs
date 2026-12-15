//! Study hooks for the AIEHash case study (feature `aiehash-study`). Not for upstream.
//!
//! `SOURMASH_FMH` picks how a scaled DNA MinHash gets its hashes from `add_sequence`:
//!
//! - unset: stock (`SeqToHashes`);
//! - `fast`: the AIEHash study's selection (`fmh_study_select`, a C ABI the build links in:
//!   AIEHash's `tools/sm/fmh_study_c.cpp` over `tools/sm/fmh_fast.h`). Which CPU arm runs,
//!   and whether whole grains go to the NPU, is chosen inside that library
//!   (`FMH_CPU_ARM`, `FMH_NPU_ELF`), not here;
//! - `write:<path>`: stock, and every call's kept hashes appended to `<path>`;
//! - `read:<path>`: the hashes replayed from `<path>` (the "free" arm); a call with no
//!   recorded hashes panics rather than computing them.
//!
//! A call is keyed by a hash of its whole sequence, k, seed and max_hash.
//! Writing refuses a key seen before with different hashes.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::sync::{Mutex, OnceLock};

use crate::Error;
use crate::signature::{SeqToHashes, SigsTrait};

unsafe extern "C" {
    fn fmh_study_select(
        seq: *const u8,
        len: usize,
        k: usize,
        seed: u64,
        max_hash: u64,
        n: *mut usize,
    ) -> *const u64;
}

enum Mode {
    Stock,
    Fast,
    Write(Mutex<(BufWriter<File>, HashMap<u64, Vec<u64>>)>),
    Read(HashMap<u64, Vec<u64>>),
}

fn mode() -> &'static Mode {
    static MODE: OnceLock<Mode> = OnceLock::new();
    MODE.get_or_init(|| {
        let v = std::env::var("SOURMASH_FMH").unwrap_or_default();
        if v.is_empty() {
            Mode::Stock
        } else if v == "fast" {
            Mode::Fast
        } else if let Some(p) = v.strip_prefix("write:") {
            let f = File::create(p).expect("SOURMASH_FMH write: cannot create");
            Mode::Write(Mutex::new((BufWriter::new(f), HashMap::new())))
        } else if let Some(p) = v.strip_prefix("read:") {
            Mode::Read(load(p))
        } else {
            panic!("SOURMASH_FMH: unknown mode {v}");
        }
    })
}

pub fn active() -> bool {
    !matches!(mode(), Mode::Stock)
}

fn key(seq: &[u8], k: usize, seed: u64, max_hash: u64) -> u64 {
    // The whole sequence, a word at a time: ~0.1 ns per base, charged to the replay arm.
    let mut h: u64 = 0xcbf29ce484222325 ^ (seq.len() as u64);
    let mut mix = |x: u64| {
        h = (h ^ x).wrapping_mul(0x9E3779B97F4A7C15);
        h ^= h >> 29;
    };
    mix(k as u64);
    mix(seed);
    mix(max_hash);
    let mut chunks = seq.chunks_exact(8);
    for c in &mut chunks {
        mix(u64::from_le_bytes(c.try_into().unwrap()));
    }
    for &b in chunks.remainder() {
        mix(b as u64);
    }
    h
}

fn load(path: &str) -> HashMap<u64, Vec<u64>> {
    let mut bytes = Vec::new();
    File::open(path)
        .expect("SOURMASH_FMH read: cannot open")
        .read_to_end(&mut bytes)
        .unwrap();
    let words: Vec<u64> = bytes
        .chunks_exact(8)
        .map(|c| u64::from_le_bytes(c.try_into().unwrap()))
        .collect();
    let mut map = HashMap::new();
    let mut i = 0;
    while i < words.len() {
        let (k, n) = (words[i], words[i + 1] as usize);
        let hashes = words[i + 2..i + 2 + n].to_vec();
        if let Some(old) = map.insert(k, hashes.clone()) {
            assert_eq!(old, hashes, "SOURMASH_FMH read: key collision");
        }
        i += 2 + n;
    }
    map
}

fn stock_hashes<T: SigsTrait>(
    mh: &T,
    max_hash: u64,
    seq: &[u8],
    force: bool,
) -> Result<Vec<u64>, Error> {
    let mut out = Vec::new();
    for h in SeqToHashes::new(seq, mh.ksize(), force, false, mh.hash_function(), mh.seed())? {
        let h = h?;
        if h != 0 && h <= max_hash {
            out.push(h);
        }
    }
    Ok(out)
}

/// The hook, for either MinHash type (`max_hash` is the sketch's): `None` leaves the call to
/// the stock path.
pub fn add_sequence<T: SigsTrait>(
    mh: &mut T,
    max_hash: u64,
    seq: &[u8],
    force: bool,
) -> Option<Result<(), Error>> {
    if !force || !mh.hash_function().dna() || max_hash == 0 || seq.len() < mh.ksize() {
        return None;
    }
    let (k, seed) = (mh.ksize(), mh.seed());
    match mode() {
        Mode::Stock => None,
        Mode::Fast => {
            let mut n = 0usize;
            let p = unsafe { fmh_study_select(seq.as_ptr(), seq.len(), k, seed, max_hash, &mut n) };
            let hashes = unsafe { std::slice::from_raw_parts(p, n) };
            for &h in hashes {
                mh.add_hash(h);
            }
            Some(Ok(()))
        }
        Mode::Write(w) => {
            let hashes = match stock_hashes(mh, max_hash, seq, force) {
                Ok(h) => h,
                Err(e) => return Some(Err(e)),
            };
            let key = key(seq, k, seed, max_hash);
            {
                let mut g = w.lock().unwrap();
                if let Some(old) = g.1.get(&key) {
                    assert_eq!(old, &hashes, "SOURMASH_FMH write: key collision");
                } else {
                    g.1.insert(key, hashes.clone());
                    let mut buf = Vec::with_capacity(16 + 8 * hashes.len());
                    buf.extend_from_slice(&key.to_le_bytes());
                    buf.extend_from_slice(&(hashes.len() as u64).to_le_bytes());
                    for h in &hashes {
                        buf.extend_from_slice(&h.to_le_bytes());
                    }
                    g.0.write_all(&buf).unwrap();
                    g.0.flush().unwrap();
                }
            }
            for h in hashes {
                mh.add_hash(h);
            }
            Some(Ok(()))
        }
        Mode::Read(map) => {
            let hashes = map
                .get(&key(seq, k, seed, max_hash))
                .expect("SOURMASH_FMH read: no recorded hashes for this sequence");
            for &h in hashes {
                mh.add_hash(h);
            }
            Some(Ok(()))
        }
    }
}
