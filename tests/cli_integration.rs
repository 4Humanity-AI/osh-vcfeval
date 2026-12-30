use std::fs;
use std::path::PathBuf;
use std::process::Command;

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("osh_vcfeval_it_{}_{}", name, std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn synthetic_diploid_equiv_and_determinism() {
    let dir = temp_dir("det");
    let ref_fa = dir.join("ref.fa");
    let base_vcf = dir.join("base.vcf");
    let call_vcf = dir.join("call.vcf");
    let bed = dir.join("eval.bed");

    // 120 bp toy reference with a homopolymer run of 8 A's at 1-based positions 41..=48
    let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAAAAAAAAGGCCTTAAGGCCTTAAGGCCTTAAGGCCTTAAGGCCTTAACGTACGTACGTACGTACGTACGTACGTACGT";
    // Verify exact 1-based bases used in VCF below
    assert_eq!(&seq[9..10], "C");
    assert_eq!(&seq[40..48], "AAAAAAAA");
    assert_eq!(&seq[79..80], "A");
    assert_eq!(&seq[104..105], "C");
    fs::write(&ref_fa, format!(">chr1\n{seq}\n")).unwrap();
    fs::write(&bed, "chr1\t0\t119\n").unwrap();

    // Baseline: SNV at 10 (C->T het), left-aligned deletion at 41 (AA->A hom), insertion at 80 (A->AT het)
    let hdr = "##fileformat=VCFv4.2\n\
               ##contig=<ID=chr1,length=119>\n\
               ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
               #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";
    let base_body = "chr1\t10\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n\
                     chr1\t41\t.\tAA\tA\t60\tPASS\t.\tGT\t1/1\n\
                     chr1\t80\t.\tA\tAT\t55\tPASS\t.\tGT\t0|1\n";
    // Call: exact SNV at 10, right-shifted equivalent deletion inside poly-A run at 46, phase-flipped ins at 80, plus 1 FP at 105
    let call_body = "chr1\t10\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n\
                     chr1\t46\t.\tAA\tA\t60\tPASS\t.\tGT\t1/1\n\
                     chr1\t80\t.\tA\tAT\t55\tPASS\t.\tGT\t1|0\n\
                     chr1\t105\t.\tC\tG\t20\tPASS\t.\tGT\t0/1\n";
    fs::write(&base_vcf, format!("{hdr}{base_body}")).unwrap();
    fs::write(&call_vcf, format!("{hdr}{call_body}")).unwrap();

    let bin = env!("CARGO_BIN_EXE_osh-vcfeval");
    let out1 = dir.join("out_t1");
    let out4 = dir.join("out_t4");

    for (out, t) in [(&out1, "1"), (&out4, "4")] {
        let status = Command::new(bin)
            .args([
                "-b", base_vcf.to_str().unwrap(),
                "-c", call_vcf.to_str().unwrap(),
                "-e", bed.to_str().unwrap(),
                "-t", ref_fa.to_str().unwrap(),
                "-o", out.to_str().unwrap(),
                "-T", t,
            ])
            .status()
            .expect("run osh-vcfeval");
        assert!(status.success(), "osh-vcfeval failed for -T {t}");
    }

    let s1 = fs::read_to_string(out1.join("summary.txt")).unwrap();
    let s4 = fs::read_to_string(out4.join("summary.txt")).unwrap();
    assert_eq!(s1, s4, "t=1 and t=4 summary.txt must be identical");
    // Expect TP_base=3, TP_call=3, FP=1, FN=0 on the final None threshold line
    let none_line = s1.lines().find(|l| l.trim_start().starts_with("None")).expect("None line");
    let cols: Vec<&str> = none_line.split_whitespace().collect();
    assert_eq!(cols[1], "3", "expected TP_base=3, got: {none_line}");
    assert_eq!(cols[2], "3", "expected TP_call=3, got: {none_line}");
    assert_eq!(cols[3], "1", "expected FP=1, got: {none_line}");
    assert_eq!(cols[4], "0", "expected FN=0, got: {none_line}");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_spanning_deletion_star_and_phase_strict() {
    let dir = temp_dir("star_phase");
    let ref_fa = dir.join("ref.fa");
    let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    // pos 10 (0-based 9) = C, pos 11 (0-based 10) = G, pos 20 (0-based 19) = T
    assert_eq!(&seq[9..11], "CG");
    assert_eq!(&seq[19..20], "T");
    fs::write(&ref_fa, format!(">chr1\n{seq}\n")).unwrap();

    let hdr = "##fileformat=VCFv4.2\n\
               ##contig=<ID=chr1,length=64>\n\
               ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
               ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n\
               #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";

    // Case A: Spanning deletion `1|2` ALT=T,* with no overlapping deletion matches het `0|1` ALT=T,
    // and `0|1` ALT=* is skipped (matching RTG Tools 3.13 c3/d4/d8).
    let base_star = dir.join("b_star.vcf");
    let call_star = dir.join("c_star.vcf");
    fs::write(
        &base_star,
        format!("{hdr}chr1\t10\t.\tC\tT,*\t50\tPASS\t.\tGT\t1|2\nchr1\t20\t.\tT\t*\t50\tPASS\t.\tGT\t0|1\n"),
    )
    .unwrap();
    fs::write(
        &call_star,
        format!("{hdr}chr1\t10\t.\tC\tT\t50\tPASS\t.\tGT\t0|1\n"),
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_osh-vcfeval");
    let out_star = dir.join("out_star");
    assert!(Command::new(bin)
        .args(["-b", base_star.to_str().unwrap(), "-c", call_star.to_str().unwrap(), "-t", ref_fa.to_str().unwrap(), "-o", out_star.to_str().unwrap(), "-T", "1"])
        .status()
        .unwrap()
        .success());
    let m_star = fs::read_to_string(out_star.join("metrics.json")).unwrap();
    assert!(m_star.contains("\"total_baseline\": 1"), "expected total_baseline=1 (1|2 star retained, 0|1 * skipped): {m_star}");
    assert!(m_star.contains("\"tp_base\":1.00"), "expected tp_base=1: {m_star}");
    assert!(m_star.contains("\"fp\":0.00"), "expected fp=0: {m_star}");
    assert!(m_star.contains("\"fn\":0.00"), "expected fn=0: {m_star}");

    // Case B: cis vs trans PS=10 under default vs --phase-strict
    let base_mnv = dir.join("b_mnv.vcf");
    let call_cis = dir.join("c_cis.vcf");
    let call_trans = dir.join("c_trans.vcf");
    fs::write(&base_mnv, format!("{hdr}chr1\t10\t.\tCG\tTA\t50\tPASS\t.\tGT:PS\t0|1:10\n")).unwrap();
    fs::write(&call_cis, format!("{hdr}chr1\t10\t.\tC\tT\t50\tPASS\t.\tGT:PS\t0|1:10\nchr1\t11\t.\tG\tA\t50\tPASS\t.\tGT:PS\t0|1:10\n")).unwrap();
    fs::write(&call_trans, format!("{hdr}chr1\t10\t.\tC\tT\t50\tPASS\t.\tGT:PS\t0|1:10\nchr1\t11\t.\tG\tA\t50\tPASS\t.\tGT:PS\t1|0:10\n")).unwrap();

    for (label, cvcf, extra, exp_tp) in [
        ("def_trans", &call_trans, None, "\"tp_base\":1.00"),
        ("strict_cis", &call_cis, Some("--phase-strict"), "\"tp_base\":1.00"),
        ("strict_trans", &call_trans, Some("--phase-strict"), "\"tp_base\":0.00"),
    ] {
        let od = dir.join(label);
        let mut cmd = Command::new(bin);
        cmd.args(["-b", base_mnv.to_str().unwrap(), "-c", cvcf.to_str().unwrap(), "-t", ref_fa.to_str().unwrap(), "-o", od.to_str().unwrap(), "-T", "1"]);
        if let Some(f) = extra {
            cmd.arg(f);
        }
        assert!(cmd.status().unwrap().success(), "failed {label}");
        let m = fs::read_to_string(od.join("metrics.json")).unwrap();
        assert!(m.contains(exp_tp), "{label} expected {exp_tp}, got: {m}");
    }

    let _ = fs::remove_dir_all(&dir);
}
