//! Study hooks for the AIEHash case study (feature `aiehash-study`). Not for upstream.
//!
//! `SOURMASH_FMH` picks how a scaled DNA MinHash gets its hashes from `add_sequence`:
//!
//! - unset: stock (`SeqToHashes`);
//! - `fast`: the AIEHash study's CPU selection (`fmh_study_select`, a C ABI over
//!   `sourmash-study/fmh_fast.h`, linked by the build).

use std::sync::OnceLock;

use crate::Error;
use crate::signature::SigsTrait;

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
}

fn mode() -> &'static Mode {
    static MODE: OnceLock<Mode> = OnceLock::new();
    MODE.get_or_init(|| {
        let v = std::env::var("SOURMASH_FMH").unwrap_or_default();
        if v.is_empty() {
            Mode::Stock
        } else if v == "fast" {
            Mode::Fast
        } else {
            panic!("SOURMASH_FMH: unknown mode {v}");
        }
    })
}

pub fn active() -> bool {
    !matches!(mode(), Mode::Stock)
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
    }
}
