#![forbid(unsafe_code)]

//! Pure Safe Rust diploid haplotype-equivalence VCF evaluator (`osh-vcfeval`).

use std::path::PathBuf;
use std::process;

use osh_vcfeval::vcfeval::{evaluate_vcfs, VcfevalConfig};

fn usage() -> ! {
    eprintln!(
        "osh-vcfeval -- Pure Safe Rust diploid haplotype-equivalence VCF evaluator (#![forbid(unsafe_code)])\n\n\
         USAGE:\n  \
           osh-vcfeval -b <baseline.vcf[.gz]> -c <calls.vcf[.gz]> -t <ref.fa[.gz]> -o <out_dir> [OPTIONS]\n\n\
         OPTIONS:\n  \
           -e, --evaluation-regions <BED>   Evaluation region BED (`.bed`/`.bed.gz`)\n  \
               --bed-regions <BED>          Restriction region BED (`.bed`/`.bed.gz`)\n  \
           -T, --threads <N>                Worker threads (default: 1)\n  \
               --vcf-score-field <FIELD>    QUAL (default), GQ, INFO.<TAG>, or NONE\n  \
               --roc-subset <LIST>          Comma-separated subset: snp,indel (default: snp,indel)\n  \
               --squash-ploidy              Ignore zygosity differences (treat hets/homs equivalently)\n  \
               --phase-strict               Enforce PS phase-block orientation concordance for phased calls\n  \
               --ref-overlap                Allow overlapping raw REF spans on the same side (RTG --ref-overlap)\n  \
               --all-records                Do not filter non-PASS records\n  \
               --max-paths <N>              Max unresolved paths per region (default: 50000)\n  \
               --sample <BASE[,CALL]>       Sample name(s) in baseline and calls VCF\n  \
               --no-vcf-out                 Skip emitting tp/tp-baseline/fp/fn.vcf.gz(.tbi)\n  \
           -V, --version                    Show version\n  \
           -h, --help                       Show this help"
    );
    process::exit(2);
}

fn parse_args() -> VcfevalConfig {
    let args: Vec<String> = std::env::args().collect();
    if args.len() <= 1 {
        usage();
    }
    let mut cfg = VcfevalConfig {
        cmdline: args.join(" "),
        ..VcfevalConfig::default()
    };

    let mut i = 1usize;
    let next_val = |idx: &mut usize, flag: &str| -> String {
        *idx += 1;
        if *idx >= args.len() {
            eprintln!("osh-vcfeval: missing value for {flag}");
            process::exit(2);
        }
        args[*idx].clone()
    };

    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => usage(),
            "-V" | "--version" => {
                println!("osh-vcfeval {}", env!("CARGO_PKG_VERSION"));
                process::exit(0);
            }
            "-b" | "--baseline" => cfg.baseline = PathBuf::from(next_val(&mut i, "-b")),
            "-c" | "--calls" => cfg.calls = PathBuf::from(next_val(&mut i, "-c")),
            "-e" | "--evaluation-regions" => {
                cfg.evaluation_regions = Some(PathBuf::from(next_val(&mut i, "-e")))
            }
            "--bed-regions" => {
                cfg.bed_regions = Some(PathBuf::from(next_val(&mut i, "--bed-regions")))
            }
            "-t" | "--template" => cfg.template = PathBuf::from(next_val(&mut i, "-t")),
            "-o" | "--output" => cfg.output = PathBuf::from(next_val(&mut i, "-o")),
            "-T" | "--threads" => {
                let s = next_val(&mut i, "-T");
                cfg.threads = s.parse().unwrap_or_else(|_| {
                    eprintln!("osh-vcfeval: invalid --threads value `{s}`");
                    process::exit(2);
                });
            }
            "--vcf-score-field" => cfg.score_field = next_val(&mut i, "--vcf-score-field"),
            "--roc-subset" => {
                let s = next_val(&mut i, "--roc-subset");
                cfg.roc_snp = false;
                cfg.roc_indel = false;
                for tok in s.split(',') {
                    match tok.trim().to_ascii_lowercase().as_str() {
                        "snp" | "snv" => cfg.roc_snp = true,
                        "indel" => cfg.roc_indel = true,
                        "" | "all" => {}
                        other => {
                            eprintln!("osh-vcfeval: unsupported --roc-subset `{other}`");
                            process::exit(2);
                        }
                    }
                }
            }
            "--squash-ploidy" => cfg.squash_ploidy = true,
            "--phase-strict" => cfg.phase_strict = true,
            "--ref-overlap" => cfg.ref_overlap = true,
            "--all-records" => cfg.all_records = true,
            "--no-vcf-out" => cfg.write_vcf_outputs = false,
            "--max-paths" => {
                let s = next_val(&mut i, "--max-paths");
                cfg.max_paths = s.parse().unwrap_or_else(|_| {
                    eprintln!("osh-vcfeval: invalid --max-paths value `{s}`");
                    process::exit(2);
                });
            }
            "--sample" => {
                let s = next_val(&mut i, "--sample");
                if let Some((b, c)) = s.split_once(',') {
                    if !b.is_empty() {
                        cfg.base_sample = Some(b.to_string());
                    }
                    if !c.is_empty() {
                        cfg.call_sample = Some(c.to_string());
                    }
                } else {
                    cfg.base_sample = Some(s.clone());
                    cfg.call_sample = Some(s);
                }
            }
            other => {
                eprintln!("osh-vcfeval: unknown argument `{other}`");
                usage();
            }
        }
        i += 1;
    }

    if cfg.baseline.as_os_str().is_empty()
        || cfg.calls.as_os_str().is_empty()
        || cfg.template.as_os_str().is_empty()
        || cfg.output.as_os_str().is_empty()
    {
        eprintln!("osh-vcfeval: -b, -c, -t, and -o are required");
        process::exit(2);
    }
    cfg
}

fn main() {
    let cfg = parse_args();
    match evaluate_vcfs(&cfg) {
        Ok(rep) => {
            println!(
                "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure"
            );
            println!("{}", "-".repeat(100));
            for pt in [&rep.weighted_best, &rep.weighted_all] {
                let tstr = pt
                    .threshold
                    .map_or_else(|| "None".to_string(), |v| format!("{:.3}", v));
                println!(
                    "{:>9}  {:>17.0}  {:>13.0}  {:>9.0}  {:>9.0}  {:>9.4}  {:>11.4}  {:>9.4}",
                    tstr,
                    pt.tp_base,
                    pt.tp_call,
                    pt.fp,
                    pt.fn_count,
                    pt.precision,
                    pt.sensitivity,
                    pt.f1
                );
            }
            if let Some(s) = &rep.snp_all {
                eprintln!(
                    "SNP   ALL: TP_base={:.0} TP_call={:.0} FP={:.0} FN={:.0} P={:.6} R={:.6} F1={:.6}",
                    s.tp_base, s.tp_call, s.fp, s.fn_count, s.precision, s.sensitivity, s.f1
                );
            }
            if let Some(s) = &rep.indel_all {
                eprintln!(
                    "INDEL ALL: TP_base={:.0} TP_call={:.0} FP={:.0} FN={:.0} P={:.6} R={:.6} F1={:.6}",
                    s.tp_base, s.tp_call, s.fp, s.fn_count, s.precision, s.sensitivity, s.f1
                );
            }
            eprintln!(
                "osh-vcfeval finished in {:.3}s (ref={:.3}s parse={:.3}s eval={:.3}s out={:.3}s, complex_regions={}, max_complexity={})",
                rep.wall_s,
                rep.ref_s,
                rep.parse_s,
                rep.eval_s,
                rep.output_s,
                rep.too_complex_regions,
                rep.max_path_complexity
            );
        }
        Err(e) => {
            eprintln!("osh-vcfeval failed: {e}");
            process::exit(1);
        }
    }
}
