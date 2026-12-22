# Sketching with libaiehash

This branch of sourmash builds scaled DNA sketches with
[libaiehash](https://github.com/BilkentCompGen/aiehash), which selects the hashes on an AMD Ryzen
AI NPU (XDNA 2) and on the CPU's AVX-512 or AVX2 units. The sketches are the same, hash for hash;
only the time to build them changes.

It is the cargo feature `aiehash`, off by default. The libaiehash repository is private, so
building with the feature needs access to it.

## What is faster

Anything that adds DNA to a scaled sketch: `sourmash sketch dna`, `MinHash.add_sequence` in
Python, the Rust API, and [branchwater](https://github.com/berkan-sahin/sourmash_plugin_branchwater/tree/aiehash)'s
`manysketch`, which gains the most because it sketches many files at once. The k-mer length may be
1 to 64; the NPU takes 21, 31 and 51, and the CPU the rest.

On 48 bacterial genomes at the default settings, `sourmash sketch dna` takes 2.9 s with `cpu` and
2.5 s with `shared`, against 5.9 s without (Ryzen AI 9 HX 370); `manysketch` gains 3 to 4.5 times.

`num` sketches, protein and skip-mer sketches, and sequences checked for invalid bases
(`force=False`) use sourmash's own code, as before.

## Build

1. Install libaiehash 0.6 (a v0.6.0 release tarball, or its `docs/BUILD.md`), and for the NPU the XRT runtime
   and driver. Without an NPU the CPU paths still work.
2. Build the wheel against it:

   ```sh
   export PKG_CONFIG_PATH=$PREFIX/lib/pkgconfig       # where libaiehash is installed
   export CARGO_NET_GIT_FETCH_WITH_CLI=true           # fetch with your own git credentials
   maturin build --release --features maturin,branchwater,aiehash --auditwheel skip
   pip install target/wheels/sourmash-*.whl
   ```

   `--auditwheel skip` matters: a wheel with its own copy of XRT's libraries does not find the
   device driver.
   If you set `CARGO_TARGET_DIR`, its last component must be `target`.
3. If `$PREFIX` is not a system directory, run with `LD_LIBRARY_PATH=$PREFIX/lib`.

## Choose where it runs

`SOURMASH_AIEHASH` is read once per process:

| value | |
| --- | --- |
| `shared` (default) | the NPU and the CPU together; other programs may use the NPU too |
| `exclusive` | the same, faster. Only when no other program uses the NPU: if one does, the hashes can be wrong |
| `cpu` | the CPU's vector units only |
| `off` | sourmash's own code |

If the NPU is missing or cannot be used, sketching runs on the CPU. The NPU is used for sequences
of a million bases or more. It takes up to 0.2 s to open, during which the CPU sketches.

## Code

`src/core/src/accel.rs`, called from `add_sequence` of the two MinHash types in
`src/core/src/sketch/minhash.rs`. Its tests compare against sourmash's own hashing:

```sh
cargo test -p sourmash --release --features aiehash --lib accel -- --nocapture
```
