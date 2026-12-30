# `osh-vcfeval`

[English](README.md) | [简体中文](README.zh-CN.md)

[![CI](https://github.com/4Humanity-AI/osh-vcfeval/actions/workflows/ci.yml/badge.svg)](https://github.com/4Humanity-AI/osh-vcfeval/actions/workflows/ci.yml)
[![Release](https://img.shields.io/badge/release-v1.1.0-blue.svg)](https://github.com/4Humanity-AI/osh-vcfeval/releases/tag/v1.1.0)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-green.svg)](LICENSE-MIT)
[![Rust 1.75+](https://img.shields.io/badge/rust-1.75%2B-orange.svg)](Cargo.toml)
[![Dependencies: 0](https://img.shields.io/badge/dependencies-0-brightgreen.svg)](Cargo.toml)
[![unsafe: forbidden](https://img.shields.io/badge/unsafe-forbidden-brightgreen.svg)](src/lib.rs)
[![GitHub Stars](https://img.shields.io/github/stars/4Humanity-AI/osh-vcfeval?style=social)](https://github.com/4Humanity-AI/osh-vcfeval)

**Zero-dependency, pure safe Rust (`#![forbid(unsafe_code)]`) diploid haplotype-equivalence VCF evaluator** — compatible with `RTG Tools vcfeval` outputs and ROC metrics, reading `.fa.gz` / `.vcf.gz` directly with no JVM and no SDF preprocessing.

Licensed under **`MIT OR Apache-2.0`** (see [`LICENSE-MIT`](LICENSE-MIT) and [`LICENSE-APACHE`](LICENSE-APACHE)).

> **License Scope:** This repository contains only the standalone open-source `osh-vcfeval` evaluator (`MIT OR Apache-2.0`). Proprietary OSH packages distributed under [`4Humanity-AI/OSH`](https://github.com/4Humanity-AI/OSH) remain governed separately by their own proprietary license.

---

## Key Features

- **Zero external crate dependencies** — Rust `std` only, `#![forbid(unsafe_code)]` across every module.
- **No JVM & no SDF database** — reads plain `.fa` (on-demand per-contig via `.fai` when present) or `.fa.gz`/`.fa.bgz`, VCF, and BED files directly.
- **Cleary et al. (2015) diploid haplotype replay** — best-first synchronization of `(B1, B2)` vs `(C1, C2)` with prefix pruning, tandem-repeat-aware island partitioning, and deterministic multithreaded execution (`t=1` vs `t=N`).
- **Built-in RFC 1951/1952 GZIP/BGZF & Tabix `.tbi` writer** — emits `tp.vcf.gz(.tbi)`, `tp-baseline.vcf.gz(.tbi)`, `fp.vcf.gz(.tbi)`, and `fn.vcf.gz(.tbi)` unless `--no-vcf-out` is passed.
- **Lightweight single binary** — ~948 KiB stripped release executable on Linux ARM64.

---

## Verified Benchmark Summary (HG002 Whole Genome)

Measured on DGX Spark (`linux/arm64/v8`, 16 threads, median of 5 alternating paired runs) against `RTG Tools 3.13` (OpenJDK 17, 16 GiB heap, pre-built `GRCh38.non-alt.sdf`):

| Metric | `osh-vcfeval v1.1.0` | `RTG Tools 3.13` | Comparison |
| --- | ---: | ---: | --- |
| Whole-genome wall time | **10.458 s** | 42.993 s | **4.111× faster** |
| Peak RSS | **1,592.84 MiB** | 14,450.09 MiB | **9.072× lower** |
| Reference preprocessing | None (`.fa.gz` directly) | Pre-built SDF required | Zero prep |
| GIAB v4.2.1 & CMRG v1.00 (20/20 cells) | `<= 0.0029 pp` max diff | Reference baseline | 100% caller ranking match |

*Note: Aggregate F1 counts are not a clinical certification. Always validate on your own truth sets and evaluation regions.*

---

## Build & Test

Requires Rust `1.75+` (`std` only, no network access needed once toolchain is installed):

```bash
git clone https://github.com/4Humanity-AI/osh-vcfeval.git
cd osh-vcfeval
cargo test --locked
cargo clippy --all-targets -- -D warnings
cargo build --release --locked
```

Optional global install:

```bash
cargo install --path .
```

Binary output: `target/release/osh-vcfeval` (or `osh-vcfeval.exe` on Windows).

---

## Usage

```bash
osh-vcfeval \
  -b HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
  -c calls.vcf.gz \
  -e HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
  -t GRCh38.fa.gz \
  -o eval_out \
  -T 16
```

### Common Options

| Option | Description |
| --- | --- |
| `-b, --baseline <VCF[.gz]>` | Truth/baseline VCF file (required) |
| `-c, --calls <VCF[.gz]>` | Query/calls VCF file (required) |
| `-t, --template <FA[.gz]>` | Reference FASTA file (required) |
| `-o, --output <DIR>` | Output directory (required) |
| `-e, --evaluation-regions <BED>` | Evaluation region BED (`.bed`/`.bed.gz`) |
| `--bed-regions <BED>` | Restriction region BED (`.bed`/`.bed.gz`) |
| `-T, --threads <N>` | Worker threads (default: `1`) |
| `--vcf-score-field <FIELD>` | `QUAL` (default), `GQ`, `INFO.<TAG>`, or `NONE` |
| `--roc-subset <LIST>` | Comma-separated: `snp,indel` (default: both) |
| `--squash-ploidy` | Ignore zygosity differences (`het` vs `hom`) |
| `--phase-strict` | Enforce `PS` phase-block orientation concordance for phased calls |
| `--ref-overlap` | Allow overlapping raw `REF` spans on the same side (`RTG --ref-overlap`) |
| `--all-records` | Include non-`PASS` records |
| `--max-paths <N>` | Max unresolved paths per region (default: `50000`) |
| `--sample <BASE[,CALL]>` | Sample name(s) in baseline and calls VCF |
| `--no-vcf-out` | Skip writing `tp/tp-baseline/fp/fn.vcf.gz(.tbi)` |
| `-V, --version` | Print version |
| `-h, --help` | Print help message |

---

## Output Files

When `-o <DIR>` completes, `osh-vcfeval` writes the following files (matching `RTG Tools vcfeval` conventions):

| File | Description |
| --- | --- |
| `summary.txt` | RTG-compatible threshold summary table (optimal F1 threshold row + `None` all-calls row) |
| `metrics.json` | Machine-readable summary (counts, P/R/F1 for weighted/SNP/INDEL, timing breakdown, `too_complex_regions`, `max_path_complexity`) |
| `weighted_roc.tsv.gz` | Combined weighted ROC 1.2 table (gzipped) |
| `snp_roc.tsv.gz` | SNP-only ROC 1.2 table (emitted when `--roc-subset` includes `snp`) |
| `indel_roc.tsv.gz` | INDEL-only ROC 1.2 table (emitted when `--roc-subset` includes `indel`) |
| `tp.vcf.gz` / `.tbi` | True-positive call records (BGZF-compressed + Tabix index; omitted with `--no-vcf-out`) |
| `tp-baseline.vcf.gz` / `.tbi` | True-positive baseline records (omitted with `--no-vcf-out`) |
| `fp.vcf.gz` / `.tbi` | False-positive call records (omitted with `--no-vcf-out`) |
| `fn.vcf.gz` / `.tbi` | False-negative baseline records (omitted with `--no-vcf-out`) |

---

## Common Recipes

- **Lowest peak RAM with uncompressed FASTA (`.fai`):** Place a standard sibling `<ref>.fa.fai` beside `<ref>.fa` so contigs are loaded on demand by byte offset instead of keeping the full reference in memory. Gzipped/BGZF FASTA (`.fa.gz` / `.fa.bgz`) and unindexed `.fa` files are stream-loaded directly with zero SDF preprocessing.
- **Multi-sample VCFs:** Pass `--sample HG002,SAMPLE_CALL` (or `--sample HG002` when both VCFs share the same sample name).
- **Fast metrics-only CI runs:** Add `--no-vcf-out` to skip writing the four BGZF/Tabix classified VCFs and emit only `summary.txt`, `metrics.json`, and `*_roc.tsv.gz`.
- **Phased concordance (`PS` blocks):** Add `--phase-strict` to enforce `PS` phase-block orientation concordance for phased calls (`|`).
- **Zygosity-agnostic comparison:** Add `--squash-ploidy` to treat `het` and `hom` calls as equivalent haplotypes.
- **RTG `--ref-overlap` parity:** Add `--ref-overlap` to allow overlapping raw `REF` spans on the same side (default matches `RTG Tools 3.13` non-overlap semantics).

---

## Rust Library Usage

Add `osh-vcfeval` as a path dependency in `Cargo.toml` and call `evaluate_vcfs` directly:

```rust
use std::path::PathBuf;
use osh_vcfeval::{evaluate_vcfs, VcfevalConfig};

fn main() -> Result<(), String> {
    let cfg = VcfevalConfig {
        baseline: PathBuf::from("truth.vcf.gz"),
        calls: PathBuf::from("calls.vcf.gz"),
        template: PathBuf::from("GRCh38.fa.gz"),
        output: PathBuf::from("eval_out"),
        evaluation_regions: Some(PathBuf::from("confident.bed")),
        threads: 8,
        ..VcfevalConfig::default()
    };
    let rep = evaluate_vcfs(&cfg)?;
    println!(
        "ALL: P={:.6} R={:.6} F1={:.6} ({:.3}s)",
        rep.weighted_all.precision,
        rep.weighted_all.sensitivity,
        rep.weighted_all.f1,
        rep.wall_s
    );
    Ok(())
}
```

---

## Citation

If you use **`osh-vcfeval`** in your research or benchmarking pipeline, please cite our work (also available via [`CITATION.cff`](CITATION.cff) and GitHub's *Cite this repository* button):

```bibtex
@software{feng_osh_vcfeval_2026,
  author  = {Feng, Binxiao and Wu, Xiaomeng},
  title   = {{osh-vcfeval}: Zero-Dependency Safe Rust Diploid Variant Evaluation and Sensitivity of Germline Callset Rankings},
  version = {1.1.0},
  year    = {2026},
  url     = {https://github.com/4Humanity-AI/osh-vcfeval},
  license = {MIT OR Apache-2.0}
}
```

### Algorithm Background

Diploid haplotype-equivalence replay follows the formulation introduced by Cleary, J. G. et al. (2015), *Comparing Variant Call Files for Performance Benchmarking of Next-Generation Sequencing Variant Calling Pipelines*, bioRxiv, `10.1101/023754`.

---

## Community

- Contributions are welcome — see [`CONTRIBUTING.md`](CONTRIBUTING.md).
- Security reports — see [`SECURITY.md`](SECURITY.md).
- Found `osh-vcfeval` useful? Consider giving this repository a **Star** on [GitHub](https://github.com/4Humanity-AI/osh-vcfeval) to help other genomics researchers discover it.

---

## Contact

- Academic & open-source inquiries: **[osh@4humanity.ai](mailto:osh@4humanity.ai)**
- Commercial inquiries: **[business@zimablueai.com](mailto:business@zimablueai.com)**
