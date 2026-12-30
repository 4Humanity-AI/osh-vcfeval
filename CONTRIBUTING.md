# Contributing to `osh-vcfeval`

Thank you for your interest in contributing to **`osh-vcfeval`**!

## Core Engineering Principles

1. **Zero external dependencies:** `Cargo.toml` must keep `[dependencies]` empty (`std` only).
2. **Pure safe Rust:** Every module must maintain `#![forbid(unsafe_code)]` with zero `unsafe` blocks.
3. **Bitwise determinism:** Multithreaded runs (`-T N`) must produce byte-identical outputs to single-threaded runs (`-T 1`).
4. **Minimal scope:** Keep changes focused on diploid haplotype-equivalence VCF evaluation, standard GZIP/BGZF/Tabix I/O, and deterministic parallel execution.

## Development & Checks

Before opening a pull request, run the full local check suite:

```bash
cargo test --locked
cargo clippy --all-targets -- -D warnings
cargo build --release --locked
```

When reporting or fixing a parity edge case against `RTG Tools vcfeval`, please include a small synthetic unit or CLI integration test (in `src/vcfeval/replay.rs` or `tests/cli_integration.rs`) reproducing the exact alleles, genotypes, and reference sequence.

## License

By submitting a contribution to this repository, you agree that your contribution will be dual-licensed under **`MIT OR Apache-2.0`** (see [`LICENSE-MIT`](LICENSE-MIT) and [`LICENSE-APACHE`](LICENSE-APACHE)), with no additional terms or conditions.
