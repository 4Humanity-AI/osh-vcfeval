# `osh-vcfeval`

[English](README.md) | [简体中文](README.zh-CN.md)

[![CI](https://github.com/4Humanity-AI/osh-vcfeval/actions/workflows/ci.yml/badge.svg)](https://github.com/4Humanity-AI/osh-vcfeval/actions/workflows/ci.yml)
[![Release](https://img.shields.io/badge/release-v1.1.0-blue.svg)](https://github.com/4Humanity-AI/osh-vcfeval/releases/tag/v1.1.0)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-green.svg)](LICENSE-MIT)
[![Rust 1.75+](https://img.shields.io/badge/rust-1.75%2B-orange.svg)](Cargo.toml)
[![Dependencies: 0](https://img.shields.io/badge/dependencies-0-brightgreen.svg)](Cargo.toml)
[![unsafe: forbidden](https://img.shields.io/badge/unsafe-forbidden-brightgreen.svg)](src/lib.rs)
[![GitHub Stars](https://img.shields.io/github/stars/4Humanity-AI/osh-vcfeval?style=social)](https://github.com/4Humanity-AI/osh-vcfeval)

**零外部依赖、纯安全 Rust（`#![forbid(unsafe_code)]`）双倍体单倍型等价 VCF 评估器**——输出格式与 ROC 指标兼容 `RTG Tools vcfeval`，无需 JVM 与 SDF 预处理即可直接读取 `.fa`/`.fa.gz`、`.vcf`/`.vcf.gz` 与 `.bed`/`.bed.gz`。

采用 **`MIT OR Apache-2.0`** 双许可开源（详见 [`LICENSE-MIT`](LICENSE-MIT) 与 [`LICENSE-APACHE`](LICENSE-APACHE)）。

> **许可范围说明：** 本仓库仅包含独立开源的 `osh-vcfeval` 评估器（`MIT OR Apache-2.0`）。[`4Humanity-AI/OSH`](https://github.com/4Humanity-AI/OSH) 中的其他专有组件仍独立受其专有许可约束，不受本开源许可影响。

---

## 核心特性

- **零外部 crate 依赖**——仅使用 Rust `std`，全部模块启用 `#![forbid(unsafe_code)]`。
- **无 JVM、无 SDF 数据库**——直接读取未压缩 `.fa`（若存在同目录 `.fai` 则按染色体按需定位读取）或 `.fa.gz`/`.fa.bgz`、VCF 与 BED 文件。
- **Cleary et al. (2015) 双倍体单倍型重放**——最优优先同步 `(B1, B2)` 与 `(C1, C2)`，支持前缀修剪、串联重复感知区间切分，以及多线程确定性输出（`t=1` 与 `t=N` 逐字节一致）。
- **内置 RFC 1951/1952 GZIP/BGZF 与 Tabix `.tbi` 流式写出**——默认输出 `tp.vcf.gz(.tbi)`、`tp-baseline.vcf.gz(.tbi)`、`fp.vcf.gz(.tbi)` 与 `fn.vcf.gz(.tbi)`（可通过 `--no-vcf-out` 跳过）。
- **轻量单二进制**——Linux ARM64 strip 后约 948 KiB（Windows x64 约 688 KiB）。

---

## HG002 全基因组实测基准摘要

测试平台：DGX Spark（`linux/arm64/v8`，16 线程，5 轮交替配对中位数），对比 `RTG Tools 3.13`（OpenJDK 17，16 GiB 堆内存，预构建 `GRCh38.non-alt.sdf`）：

| 指标 | `osh-vcfeval v1.1.0` | `RTG Tools 3.13` | 对比 |
| --- | ---: | ---: | --- |
| 全基因组总耗时 | **10.458 s** | 42.993 s | **快 4.111×** |
| 峰值内存（Peak RSS） | **1,592.84 MiB** | 14,450.09 MiB | **低 9.072×** |
| 参考基因组预处理 | 无（直读 `.fa.gz`） | 需预构建 SDF | 零预处理 |
| GIAB v4.2.1 与 CMRG v1.00（20/20 项） | 最大差 `<= 0.0029 pp` | 参考基准 | 排名 100% 一致 |

*提示：汇总 F1 指标不构成临床认证；用于生产或申报前，请在自有真值集与评估区间上完成复核。*

---

## 编译与测试

需要 Rust `1.75+`（纯 `std`，安装工具链后无需联网下载依赖）：

```bash
git clone https://github.com/4Humanity-AI/osh-vcfeval.git
cd osh-vcfeval
cargo test --locked
cargo clippy --all-targets -- -D warnings
cargo build --release --locked
```

可选全局安装：

```bash
cargo install --path .
```

编译产物位于 `target/release/osh-vcfeval`（Windows 为 `target/release/osh-vcfeval.exe`）。

---

## 快速上手

```bash
osh-vcfeval \
  -b HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
  -c calls.vcf.gz \
  -e HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
  -t GRCh38.fa.gz \
  -o eval_out \
  -T 16
```

### 常用参数

| 参数 | 说明 |
| --- | --- |
| `-b, --baseline <VCF[.gz]>` | 真值/基线 VCF 文件（必填） |
| `-c, --calls <VCF[.gz]>` | 待评估 VCF 文件（必填） |
| `-t, --template <FA[.gz]>` | 参考基因组 FASTA 文件（必填） |
| `-o, --output <DIR>` | 输出目录（必填） |
| `-e, --evaluation-regions <BED>` | 高置信评估区间 BED（`.bed`/`.bed.gz`） |
| `--bed-regions <BED>` | 限定统计区间 BED（`.bed`/`.bed.gz`） |
| `-T, --threads <N>` | 工作线程数（默认：`1`） |
| `--vcf-score-field <FIELD>` | 打分字段：`QUAL`（默认）、`GQ`、`INFO.<TAG>` 或 `NONE` |
| `--roc-subset <LIST>` | 逗号分隔的子集：`snp,indel`（默认同时输出） |
| `--squash-ploidy` | 忽略倍性/杂合纯合差异（将 `het` 与 `hom` 视为等价） |
| `--phase-strict` | 对定相变异（`\|`）强制校验 `PS` 相位块方向一致性 |
| `--ref-overlap` | 允许同侧原始 `REF` 跨度重叠（对应 `RTG --ref-overlap`） |
| `--all-records` | 保留非 `PASS` 过滤记录 |
| `--max-paths <N>` | 单个复杂区间最大未决路径数（默认：`50000`） |
| `--sample <BASE[,CALL]>` | 指定基线与待评估 VCF 的样本名 |
| `--no-vcf-out` | 跳过写出 `tp/tp-baseline/fp/fn.vcf.gz(.tbi)` |
| `-V, --version` | 打印版本号 |
| `-h, --help` | 打印帮助信息 |

---

## 输出文件说明

运行完成后，`-o <DIR>` 目录将生成以下文件（兼容 `RTG Tools vcfeval` 约定）：

| 文件 | 说明 |
| --- | --- |
| `summary.txt` | 兼容 RTG 的阈值汇总表（包含最佳 F1 阈值行与 `None` 全量行） |
| `metrics.json` | 机器可读指标摘要（加权/SNP/INDEL 的计数与 P/R/F1、各阶段耗时、`too_complex_regions`、`max_path_complexity`） |
| `weighted_roc.tsv.gz` | 综合加权 ROC 1.2 表格（gzip 压缩） |
| `snp_roc.tsv.gz` | SNP ROC 1.2 表格（`--roc-subset` 包含 `snp` 时生成） |
| `indel_roc.tsv.gz` | INDEL ROC 1.2 表格（`--roc-subset` 包含 `indel` 时生成） |
| `tp.vcf.gz` / `.tbi` | 检出真阳性记录（BGZF 压缩 + Tabix 索引；`--no-vcf-out` 时跳过） |
| `tp-baseline.vcf.gz` / `.tbi` | 基线真阳性记录（`--no-vcf-out` 时跳过） |
| `fp.vcf.gz` / `.tbi` | 假阳性记录（`--no-vcf-out` 时跳过） |
| `fn.vcf.gz` / `.tbi` | 假阴性记录（`--no-vcf-out` 时跳过） |

---

## 常见使用场景

- **更低峰值内存的参考基因组加载（`.fai`）：** 若使用未压缩 `<ref>.fa` 并在同目录提供标准 `<ref>.fa.fai`，程序会按染色体字节偏移按需加载，避免将全基因组同时驻留内存；`.fa.gz`/`.fa.bgz` 或无 `.fai` 的 `.fa` 均会直接流式解析，无需构建 SDF。
- **多样本 VCF：** 使用 `--sample HG002,SAMPLE_CALL` 分别指定基线与待评估样本名（同名时可简写为 `--sample HG002`）。
- **CI 快速纯指标回归：** 加上 `--no-vcf-out`，跳过写出 4 组 BGZF/Tabix 分类 VCF，仅生成 `summary.txt`、`metrics.json` 与 `*_roc.tsv.gz`。
- **严格相位一致性评估（`PS` 块）：** 加上 `--phase-strict`，检查定相变异（`\|`）的 `PS` 相位块极性是否一致。
- **忽略杂合/纯合差异：** 加上 `--squash-ploidy`。
- **对齐 RTG `--ref-overlap` 语义：** 默认与 `RTG Tools 3.13` 非重叠规则一致；如需允许同侧原始 `REF` 重叠，加上 `--ref-overlap`。

---

## Rust 库调用示例

在 `Cargo.toml` 中以本地路径或 git 方式引入 `osh-vcfeval`，即可直接调用 `evaluate_vcfs`：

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

## 引用

如在科研或基准评测流程中使用 **`osh-vcfeval`**，请引用我们的工作（也可点击 GitHub 页面右上角 *Cite this repository*，元数据见 [`CITATION.cff`](CITATION.cff)）：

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

### 算法背景

双倍体单倍型等价重放方法基于 Cleary, J. G. et al. (2015), *Comparing Variant Call Files for Performance Benchmarking of Next-Generation Sequencing Variant Calling Pipelines*, bioRxiv, `10.1101/023754`。

---

## 社区与贡献

- 欢迎提交 Issue 与 Pull Request，详见 [`CONTRIBUTING.md`](CONTRIBUTING.md)。
- 安全问题私密反馈，详见 [`SECURITY.md`](SECURITY.md)。
- 如果 `osh-vcfeval` 对您的研究有帮助，欢迎在 [GitHub](https://github.com/4Humanity-AI/osh-vcfeval) 点亮一颗 **Star**，帮助更多生信研究者发现这个工具。

---

## 联系方式

- 学术与开源交流：**[osh@4humanity.ai](mailto:osh@4humanity.ai)**
- 商业合作：**[business@zimablueai.com](mailto:business@zimablueai.com)**
