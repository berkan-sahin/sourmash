//! Scaled DNA sketches through libaiehash's FracMinHash selection, on an AMD Ryzen AI NPU and
//! the CPU's vector units (feature `aiehash`). See AIEHASH.md at the root of the repository.
//!
//! The selection computes exactly what [`SeqToHashes`](crate::signature::SeqToHashes) does with
//! `force`, filtered by `max_hash`, in the same order; so this changes how fast a sketch is
//! built and nothing about it. Anything else -- `num` sketches, protein and skip-mer hashes,
//! `force = false`, which must report an invalid base -- goes the way it did.
//!
//! `$SOURMASH_AIEHASH` picks where:
//!
//! - `shared` (the default): the NPU, which other processes may use too, with the CPU;
//! - `exclusive`: the same, faster, on the promise that no other process uses the NPU meanwhile.
//!   Breaking the promise can give wrong hashes;
//! - `cpu`: the CPU's vector units only;
//! - `off`: sourmash's own code.
//!
//! A machine without an NPU, or a k without an artifact for it, is `cpu`.

use std::cell::RefCell;
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

use aiehash::fracminhash::{self, FmhResult, FmhSession};
use aiehash::{Backend, ErrorKind, Flags};

use crate::Error;
use crate::signature::{SigsTrait, add_sequence_with_seqtohashes};

#[derive(Clone, Copy, PartialEq, Debug)]
enum Mode {
    Shared,
    Exclusive,
    Cpu,
    Off,
}

fn parse_mode(v: &str) -> Option<Mode> {
    match v {
        "" | "shared" => Some(Mode::Shared),
        "exclusive" => Some(Mode::Exclusive),
        "cpu" => Some(Mode::Cpu),
        "off" => Some(Mode::Off),
        _ => None,
    }
}

fn mode() -> Mode {
    static MODE: OnceLock<Mode> = OnceLock::new();
    *MODE.get_or_init(|| {
        let v = std::env::var("SOURMASH_AIEHASH").unwrap_or_default();
        parse_mode(&v).unwrap_or_else(|| {
            panic!("SOURMASH_AIEHASH={v}: expected shared, exclusive, cpu or off")
        })
    })
}

/// The k-mers the NPU takes at a time. A sequence with fewer never needs a session.
const DEVICE_KMERS: usize = 1 << 20;

/// What a session computes: k, seed, max_hash.
type Key = (u32, u64, u64);
/// Unset while the session is being opened; `None` if the NPU cannot be used for it.
type Slot = Arc<OnceLock<Option<FmhSession>>>;

/// The NPU session for `key`: one for the whole process, which all of its threads share. The
/// first sequence that could use it opens it, on a thread of its own, because that can take
/// 0.2 s, in which a CPU sketches a genome; until it is there this returns a slot without one.
/// The sessions live until the process exits.
fn session(key: Key, mode: Mode) -> Slot {
    static SESSIONS: Mutex<Option<HashMap<Key, Slot>>> = Mutex::new(None);
    let mut sessions = SESSIONS.lock().unwrap();
    let sessions = sessions.get_or_insert_with(HashMap::new);
    if let Some(slot) = sessions.get(&key) {
        return slot.clone();
    }
    let slot = Slot::default();
    sessions.insert(key, slot.clone());
    let opening = slot.clone();
    let spawned = std::thread::Builder::new()
        .name("aiehash-open".into())
        .spawn(move || {
            let _ = opening.set(open(key, mode));
        });
    if let Err(e) = spawned {
        log::warn!("no thread to open the NPU on ({e}): sketching on the CPU");
        let _ = slot.set(None);
    }
    slot
}

fn open((k, seed, max_hash): Key, mode: Mode) -> Option<FmhSession> {
    let flags = match mode {
        Mode::Exclusive => Flags::EXCLUSIVE_NPU,
        _ => Flags::NONE,
    };
    // Backend::Npu rather than Auto, so that a machine whose NPU cannot be used says why.
    let session = FmhSession::builder(k, max_hash)
        .seed(seed)
        .backend(Backend::Npu)
        .flags(flags)
        .build();
    match session {
        Ok(s) => {
            log::info!("k={k}: sketching on the NPU and the CPU");
            Some(s)
        }
        Err(e) if matches!(e.kind(), ErrorKind::NoDevice | ErrorKind::NoVariant) => {
            log::info!("k={k}: sketching on the CPU ({e})");
            None
        }
        Err(e) => {
            log::warn!("k={k}: the NPU cannot be used ({e}): sketching on the CPU");
            None
        }
    }
}

/// [`SigsTrait::add_sequence`] for a MinHash whose scaled threshold is `max_hash`.
pub(crate) fn add_sequence<T: SigsTrait>(
    mh: &mut T,
    max_hash: u64,
    seq: &[u8],
    force: bool,
) -> Result<(), Error> {
    let k = mh.ksize();
    let supported = force && max_hash != 0 && mh.hash_function().dna() && (1..=64).contains(&k);
    if !supported || seq.len() < k || mode() == Mode::Off {
        return add_sequence_with_seqtohashes(mh, seq, force);
    }
    thread_local! {
        // The selection's working memory, reused by the thread's every call.
        static RESULT: RefCell<Option<FmhResult>> = const { RefCell::new(None) };
    }
    RESULT.with_borrow_mut(|result| {
        let result = match result {
            Some(r) => r,
            None => result.insert(FmhResult::new().map_err(failed)?),
        };
        let key = (k as u32, mh.seed(), max_hash);
        let slot = (mode() != Mode::Cpu && seq.len() - k + 1 >= DEVICE_KMERS)
            .then(|| session(key, mode()));
        let hashes = match slot.as_ref().and_then(|s| s.get()) {
            Some(Some(s)) => s.select(seq, result),
            _ => fracminhash::select_cpu(key.0, key.1, key.2, seq, result),
        };
        for &hash in hashes.map_err(failed)? {
            mh.add_hash(hash);
        }
        Ok(())
    })
}

/// Only memory can run out here: a device that fails is made up for on the CPU.
fn failed(e: aiehash::Error) -> Error {
    Error::Internal {
        message: format!("aiehash: {e}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::encodings::HashFunctions;
    use crate::sketch::minhash::{KmerMinHash, KmerMinHashBTree, max_hash_for_scaled};

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        /// Bases in both cases, and a byte that is none about once in `every`.
        fn dna(&mut self, n: usize, every: usize) -> Vec<u8> {
            (0..n)
                .map(|_| match self.below(every) {
                    0 => b"NnRyX-*\xff"[self.below(8)],
                    _ => b"ACGTacgt"[self.below(8)],
                })
                .collect()
        }
    }

    fn vec_sketch(k: usize, scaled: u32, seed: u64, abund: bool) -> KmerMinHash {
        KmerMinHash::new(scaled, k as u32, HashFunctions::Murmur64Dna, seed, abund, 0)
    }
    fn tree_sketch(k: usize, scaled: u32, seed: u64, abund: bool) -> KmerMinHashBTree {
        KmerMinHashBTree::new(scaled, k as u32, HashFunctions::Murmur64Dna, seed, abund, 0)
    }

    /// The same sequences through the override and through SeqToHashes, into both MinHash types:
    /// the same hashes and abundances.
    fn check(k: usize, scaled: u32, seed: u64, abund: bool, seqs: &[Vec<u8>]) -> usize {
        let mut got = vec_sketch(k, scaled, seed, abund);
        let mut want = vec_sketch(k, scaled, seed, abund);
        let mut got_tree = tree_sketch(k, scaled, seed, abund);
        for s in seqs {
            got.add_sequence(s, true).unwrap();
            got_tree.add_sequence(s, true).unwrap();
            add_sequence_with_seqtohashes(&mut want, s, true).unwrap();
        }
        let what = format!("k={k} scaled={scaled} seed={seed} abund={abund}");
        assert_eq!(got.mins(), want.mins(), "{what}");
        assert_eq!(got.abunds(), want.abunds(), "{what}");
        assert_eq!(got_tree.mins(), want.mins(), "BTree, {what}");
        assert_eq!(got_tree.abunds(), want.abunds(), "BTree, {what}");
        want.size()
    }

    #[test]
    fn modes() {
        assert_eq!(parse_mode(""), Some(Mode::Shared));
        assert_eq!(parse_mode("shared"), Some(Mode::Shared));
        assert_eq!(parse_mode("exclusive"), Some(Mode::Exclusive));
        assert_eq!(parse_mode("cpu"), Some(Mode::Cpu));
        assert_eq!(parse_mode("off"), Some(Mode::Off));
        assert_eq!(parse_mode("on"), None);
    }

    #[test]
    fn short_sequences_match_seqtohashes() {
        let mut rng = Rng(1);
        let mut kept = 0;
        for k in [1usize, 3, 15, 21, 31, 32, 51, 57, 58, 64, 65, 80] {
            for (scaled, seed) in [(1, 42), (5, 42), (5, 0), (5, 0x1234_5678_9ABC_DEF0)] {
                let seqs: Vec<_> = (0..40)
                    .map(|i| match i {
                        0..6 => rng.dna((k + i).saturating_sub(3), 1000), // around one k-mer
                        _ => {
                            let n = rng.below(1500);
                            rng.dna(n, 150)
                        }
                    })
                    .collect();
                kept += check(k, scaled, seed, scaled == 1, &seqs);
            }
        }
        assert!(kept > 10_000);
    }

    #[test]
    fn what_is_not_accelerated_is_unchanged() {
        // A num sketch, and the error for an invalid base without `force`.
        let mut rng = Rng(2);
        let s = rng.dna(5000, 1_000_000);
        let mut got = KmerMinHash::new(0, 21, HashFunctions::Murmur64Dna, 42, false, 500);
        let mut want = got.clone();
        got.add_sequence(&s, true).unwrap();
        add_sequence_with_seqtohashes(&mut want, &s, true).unwrap();
        assert_eq!(got.mins(), want.mins());
        assert_eq!(got.size(), 500);
        let mut mh = vec_sketch(21, 1, 42, false);
        let e = mh.add_sequence(b"ACGTACGTACGTACGTACGTANACGT", false);
        assert!(matches!(e, Err(Error::InvalidDNA { .. })), "{e:?}");
    }

    /// Sequences long enough for the NPU, from several threads: while its session opens, and
    /// once it is there. Prints where the second half ran.
    #[test]
    fn long_sequences_match_seqtohashes() {
        for k in [21, 31, 51] {
            let round = |data: u64| {
                std::thread::scope(|scope| {
                    for t in 0..4 {
                        scope.spawn(move || {
                            let mut rng = Rng(data + t);
                            let seqs: Vec<_> = (0..2)
                                .map(|_| {
                                    let n = DEVICE_KMERS * (1 + rng.below(2)) + rng.below(70_000);
                                    rng.dna(n, 3000)
                                })
                                .collect();
                            assert!(check(k, 1000, 42, false, &seqs) > 1000);
                        });
                    }
                });
            };
            round(100 * k as u64);
            if matches!(mode(), Mode::Shared | Mode::Exclusive) {
                let slot = session((k as u32, 42, max_hash_for_scaled(1000)), mode());
                let on = loop {
                    match slot.get() {
                        Some(Some(s)) => break s.backend().name(),
                        Some(None) => break "the CPU: no NPU session",
                        None => std::thread::sleep(std::time::Duration::from_millis(5)),
                    }
                };
                println!("k={k}: {on}");
            }
            round(100 * k as u64 + 50);
        }
    }
}
