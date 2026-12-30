# Changelog

## v1.1.0 — Initial Standalone Open-Source Release

- Extracted zero-dependency pure safe Rust (`#![forbid(unsafe_code)]`) diploid haplotype-equivalence VCF evaluator under dual `MIT OR Apache-2.0` licensing.
- Removed all unused BAM/SAM/BAI/CSI transcoding modules so the crate contains only the minimal VCF evaluation, RFC 1951/1952 GZIP/BGZF, Tabix `.tbi`, SHA-256, and deterministic parallel execution primitives.
- Added `-V` / `--version` flag, standalone `Cargo.toml`, MIT and Apache-2.0 license texts, README, and cross-platform GitHub Actions CI (`ubuntu-latest`, `macos-latest`, `windows-latest`).
