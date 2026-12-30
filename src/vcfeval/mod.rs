#![forbid(unsafe_code)]

//! Pure Safe Rust diploid haplotype-equivalence VCF evaluator (`osh-vcfeval`, `#![forbid(unsafe_code)]`).
//!
//! Uses bounded-memory streaming BGZF decompression (`for_each_decompressed_chunk`), stack-inline
//! alleles (`AlleleSeq`), per-contig on-demand FASTA `.fai` loading, parallel island evaluation via
//! [`par_map_ordered`], per-batch [`RocAccum`] reduction, and [`StreamingIndexedVcfWriter`] outputs.

pub mod replay;

use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::time::Instant;

use crate::bgzf::{
    compress_bgzf, for_each_decompressed_chunk, sha256_hex, StreamingIndexedVcfWriter,
};
use crate::io::read_string_auto;
use crate::parallel::par_map_ordered;
use replay::{
    classify_genotype, evaluate_island, partition_islands, trim_allele, EvalVariant, Genotype,
    IslandEvalResult, IslandSpan, RocAccum, VarKind,
};

/// Configuration for an [`evaluate_vcfs`] run.
#[derive(Clone, Debug)]
pub struct VcfevalConfig {
    pub baseline: PathBuf,
    pub calls: PathBuf,
    pub template: PathBuf,
    pub output: PathBuf,
    pub evaluation_regions: Option<PathBuf>,
    pub bed_regions: Option<PathBuf>,
    pub threads: usize,
    pub score_field: String,
    pub roc_snp: bool,
    pub roc_indel: bool,
    pub squash_ploidy: bool,
    pub phase_strict: bool,
    pub ref_overlap: bool,
    pub all_records: bool,
    pub max_paths: usize,
    pub base_sample: Option<String>,
    pub call_sample: Option<String>,
    pub write_vcf_outputs: bool,
    pub cmdline: String,
}

impl Default for VcfevalConfig {
    fn default() -> Self {
        Self {
            baseline: PathBuf::new(),
            calls: PathBuf::new(),
            template: PathBuf::new(),
            output: PathBuf::new(),
            evaluation_regions: None,
            bed_regions: None,
            threads: 1,
            score_field: "QUAL".to_string(),
            roc_snp: true,
            roc_indel: true,
            squash_ploidy: false,
            phase_strict: false,
            ref_overlap: false,
            all_records: false,
            max_paths: 50_000,
            base_sample: None,
            call_sample: None,
            write_vcf_outputs: true,
            cmdline: "osh-vcfeval".to_string(),
        }
    }
}

/// Summary metrics for one ROC threshold row.
#[derive(Clone, Debug)]
pub struct RocPoint {
    pub threshold: Option<f64>,
    pub tp_base: f64,
    pub fp: f64,
    pub tp_call: f64,
    pub fn_count: f64,
    pub precision: f64,
    pub sensitivity: f64,
    pub f1: f64,
}

impl RocPoint {
    fn from_counts(
        threshold: Option<f64>,
        tp_base: f64,
        fp: f64,
        tp_call: f64,
        total_base: f64,
    ) -> Self {
        let fn_count = (total_base - tp_base).max(0.0);
        let precision = if tp_call + fp > 0.0 {
            tp_call / (tp_call + fp)
        } else {
            1.0
        };
        let sensitivity = if tp_base + fn_count > 0.0 {
            tp_base / (tp_base + fn_count)
        } else {
            0.0
        };
        let f1 = if precision + sensitivity > 0.0 {
            2.0 * precision * sensitivity / (precision + sensitivity)
        } else {
            0.0
        };
        Self {
            threshold,
            tp_base,
            fp,
            tp_call,
            fn_count,
            precision,
            sensitivity,
            f1,
        }
    }
}

/// Full structured summary returned by [`evaluate_vcfs`].
#[derive(Clone, Debug)]
pub struct VcfevalReport {
    pub total_baseline: usize,
    pub total_calls: usize,
    pub calls_outside_eval: usize,
    pub calls_raw_passed: usize,
    pub skipped_baseline: usize,
    pub skipped_calls: usize,
    pub too_complex_regions: usize,
    pub max_path_complexity: usize,
    pub weighted_best: RocPoint,
    pub weighted_all: RocPoint,
    pub snp_all: Option<RocPoint>,
    pub snp_best: Option<RocPoint>,
    pub indel_all: Option<RocPoint>,
    pub indel_best: Option<RocPoint>,
    pub snp_bias_factor: f64,
    pub indel_bias_factor: f64,
    pub parse_s: f64,
    pub ref_s: f64,
    pub eval_s: f64,
    pub output_s: f64,
    pub wall_s: f64,
}

#[derive(Default)]
struct BedMap {
    by_contig: HashMap<String, Vec<(u32, u32)>>,
}

impl BedMap {
    fn from_path(path: &Path) -> Result<Self, String> {
        let text = read_string_auto(path)?;
        let mut by_contig: HashMap<String, Vec<(u32, u32)>> = HashMap::new();
        for (lno, line) in text.lines().enumerate() {
            let trimmed = line.trim();
            if trimmed.is_empty()
                || trimmed.starts_with('#')
                || trimmed.starts_with("track ")
                || trimmed.starts_with("browser ")
            {
                continue;
            }
            let mut it = trimmed.split('\t');
            let chrom = it
                .next()
                .ok_or_else(|| format!("{}:{}: missing BED chrom", path.display(), lno + 1))?;
            let start: u32 = it
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| format!("{}:{}: invalid BED start", path.display(), lno + 1))?;
            let end: u32 = it
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| format!("{}:{}: invalid BED end", path.display(), lno + 1))?;
            if end > start {
                by_contig
                    .entry(chrom.to_string())
                    .or_default()
                    .push((start, end));
            }
        }
        for ivs in by_contig.values_mut() {
            ivs.sort_unstable();
            let mut merged: Vec<(u32, u32)> = Vec::with_capacity(ivs.len());
            for &(s, e) in ivs.iter() {
                if let Some(last) = merged.last_mut().filter(|l| s <= l.1) {
                    last.1 = last.1.max(e);
                } else {
                    merged.push((s, e));
                }
            }
            *ivs = merged;
        }
        Ok(Self { by_contig })
    }

    /// True if half-open interval `[start, end)` overlaps any BED interval (or within `pad` bp).
    #[inline]
    fn overlaps_padded(&self, contig: &str, start: u32, end: u32, pad: u32) -> bool {
        let Some(ivs) = self.by_contig.get(contig) else {
            return false;
        };
        let qs = start.saturating_sub(pad);
        let qe = end.saturating_add(pad);
        let pos = ivs.partition_point(|&(_, e)| e <= qs);
        pos < ivs.len() && ivs[pos].0 < qe
    }
}

#[derive(Clone)]
struct FaiEntry {
    name: String,
    len: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}

fn load_fai(fa_path: &Path) -> Result<Option<Vec<FaiEntry>>, String> {
    let fai_path = PathBuf::from(format!("{}.fai", fa_path.display()));
    if !fai_path.is_file() {
        return Ok(None);
    }
    let text = fs::read_to_string(&fai_path)
        .map_err(|e| format!("failed reading {}: {}", fai_path.display(), e))?;
    let mut entries = Vec::new();
    for line in text.lines() {
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 5 {
            return Err(format!("invalid .fai line in {}", fai_path.display()));
        }
        entries.push(FaiEntry {
            name: cols[0].to_string(),
            len: cols[1].parse().map_err(|_| "invalid .fai len".to_string())?,
            offset: cols[2].parse().map_err(|_| "invalid .fai offset".to_string())?,
            line_bases: cols[3]
                .parse()
                .map_err(|_| "invalid .fai line_bases".to_string())?,
            line_bytes: cols[4]
                .parse()
                .map_err(|_| "invalid .fai line_bytes".to_string())?,
        });
    }
    Ok(Some(entries))
}

fn read_contig_from_fai(fa_path: &Path, ent: &FaiEntry) -> Result<Vec<u8>, String> {
    let mut f = File::open(fa_path).map_err(|e| format!("{}: {}", fa_path.display(), e))?;
    f.seek(SeekFrom::Start(ent.offset))
        .map_err(|e| format!("seek {}: {}", fa_path.display(), e))?;
    let lines = if ent.line_bases == 0 {
        0
    } else {
        ent.len.div_ceil(ent.line_bases)
    };
    let rem_bases = if ent.line_bases == 0 {
        0
    } else {
        ent.len % ent.line_bases
    };
    let byte_span = if lines == 0 {
        0
    } else if rem_bases == 0 {
        lines * ent.line_bytes
    } else {
        (lines - 1) * ent.line_bytes + rem_bases
    };
    let mut raw = vec![0u8; byte_span as usize];
    f.read_exact(&mut raw)
        .map_err(|e| format!("read {}: {}", fa_path.display(), e))?;
    let mut seq = Vec::with_capacity(ent.len as usize);
    for &b in &raw {
        if !b.is_ascii_whitespace() {
            seq.push(b.to_ascii_uppercase());
        }
    }
    if seq.len() != ent.len as usize {
        return Err(format!(
            "contig {} length mismatch: expected {}, got {}",
            ent.name,
            ent.len,
            seq.len()
        ));
    }
    Ok(seq)
}

enum RefSource {
    Fai {
        fa_path: PathBuf,
        order: Vec<String>,
        entries: Vec<FaiEntry>,
    },
    InMemory {
        order: Vec<String>,
        seqs: Vec<Option<Vec<u8>>>,
    },
}

fn is_gzip_magic(path: &Path) -> bool {
    let mut f = match File::open(path) {
        Ok(f) => f,
        Err(_) => return false,
    };
    let mut magic = [0u8; 2];
    f.read_exact(&mut magic).is_ok() && magic == [0x1f, 0x8b]
}

impl RefSource {
    fn open(fa_path: &Path) -> Result<Self, String> {
        if fa_path.is_dir() {
            return Err(format!(
                "--template `{}` is a directory; osh-vcfeval reads FASTA directly (.fa / .fa.gz + optional .fai), no RTG .sdf needed",
                fa_path.display()
            ));
        }
        // Raw `.fai` offsets index uncompressed bytes only; for gzip/BGZF FASTA,
        // stream-decompress directly without holding a second full uncompressed copy.
        if !is_gzip_magic(fa_path) {
            if let Some(entries) = load_fai(fa_path)? {
                let mut order = Vec::with_capacity(entries.len());
                for e in &entries {
                    order.push(e.name.clone());
                }
                return Ok(Self::Fai {
                    fa_path: fa_path.to_path_buf(),
                    order,
                    entries,
                });
            }
        }

        // Fallback when no uncompressed `.fai` is usable: stream FASTA chunks into per-contig vectors.
        let raw_bytes = fs::read(fa_path).map_err(|e| format!("{}: {}", fa_path.display(), e))?;
        let mut order = Vec::new();
        let mut seqs: Vec<Option<Vec<u8>>> = Vec::new();
        let mut cur_seq: Vec<u8> = Vec::new();
        let mut in_seq = false;
        let mut carry: Vec<u8> = Vec::with_capacity(4096);
        let mut process_line = |raw_line: &[u8]| {
            let mut ln = raw_line;
            while ln.last().is_some_and(|&b| b == b'\n' || b == b'\r') {
                ln = &ln[..ln.len() - 1];
            }
            if ln.starts_with(b">") {
                if in_seq {
                    seqs.push(Some(std::mem::take(&mut cur_seq)));
                }
                let header = String::from_utf8_lossy(&ln[1..]);
                let name = header.split_whitespace().next().unwrap_or("").to_string();
                order.push(name);
                in_seq = true;
            } else if in_seq {
                for &b in ln {
                    if !b.is_ascii_whitespace() {
                        cur_seq.push(b.to_ascii_uppercase());
                    }
                }
            }
        };
        let mut consume_lines = |buf: &[u8]| {
            let mut p = 0usize;
            while p < buf.len() {
                if let Some(rel) = buf[p..].iter().position(|&b| b == b'\n') {
                    process_line(&buf[p..p + rel + 1]);
                    p += rel + 1;
                } else {
                    break;
                }
            }
            p
        };
        for_each_decompressed_chunk(&raw_bytes, 1, 256, |chunk| {
            if carry.is_empty() {
                let done = consume_lines(chunk);
                if done < chunk.len() {
                    carry.extend_from_slice(&chunk[done..]);
                }
            } else {
                carry.extend_from_slice(chunk);
                let done = consume_lines(&carry);
                if done > 0 {
                    let rem = carry.len() - done;
                    carry.copy_within(done.., 0);
                    carry.truncate(rem);
                }
            }
            Ok(())
        })?;
        if !carry.is_empty() {
            process_line(&carry);
        }
        if in_seq {
            seqs.push(Some(cur_seq));
        }
        Ok(Self::InMemory { order, seqs })
    }

    fn contig_order(&self) -> &[String] {
        match self {
            Self::Fai { order, .. } | Self::InMemory { order, .. } => order,
        }
    }

    fn take_contig(&mut self, id: usize) -> Result<Vec<u8>, String> {
        match self {
            Self::Fai {
                fa_path, entries, ..
            } => read_contig_from_fai(fa_path, &entries[id]),
            Self::InMemory { seqs, order, .. } => seqs[id]
                .take()
                .ok_or_else(|| format!("missing sequence for contig {}", order[id])),
        }
    }
}

#[inline]
fn fnv1a_upper(bytes: &[u8]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for &b in bytes {
        h ^= u64::from(b.to_ascii_uppercase());
        h = h.wrapping_mul(0x0100_0000_01b3u64);
    }
    h
}

fn split_newline_chunks(body: &[u8], target_bytes: usize) -> Vec<(usize, usize)> {
    if body.is_empty() {
        return Vec::new();
    }
    let step = target_bytes.max(64 * 1024);
    let mut chunks = Vec::new();
    let mut start = 0usize;
    while start < body.len() {
        let mut end = (start + step).min(body.len());
        if end < body.len() {
            if let Some(rel) = body[end..].iter().position(|&b| b == b'\n') {
                end += rel + 1;
            } else {
                end = body.len();
            }
        }
        chunks.push((start, end));
        start = end;
    }
    chunks
}

#[derive(Clone, Copy)]
enum ScoreMode<'a> {
    Qual,
    FormatTag(&'a str),
    InfoTag(&'a str),
    None,
}

fn parse_score_mode(s: &str) -> ScoreMode<'_> {
    if s.eq_ignore_ascii_case("QUAL") {
        ScoreMode::Qual
    } else if s.eq_ignore_ascii_case("NONE") {
        ScoreMode::None
    } else if let Some(rest) = s.strip_prefix("INFO.") {
        ScoreMode::InfoTag(rest)
    } else {
        ScoreMode::FormatTag(s)
    }
}

#[inline]
fn is_valid_acgt(b: &[u8]) -> bool {
    !b.is_empty()
        && b.iter()
            .all(|&c| matches!(c.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
}

fn parse_gt_indices(gt_str: &str) -> Option<(Option<usize>, Option<usize>, bool)> {
    let bytes = gt_str.as_bytes();
    let sep = bytes.iter().position(|&b| b == b'/' || b == b'|');
    let parse_one = |s: &str| -> Option<Option<usize>> {
        if s == "." {
            Some(None)
        } else {
            Some(Some(s.parse::<usize>().ok()?))
        }
    };
    if let Some(sp) = sep {
        let phased = bytes[sp] == b'|';
        let a = parse_one(&gt_str[..sp])?;
        let b = parse_one(&gt_str[sp + 1..])?;
        Some((a, b, phased))
    } else {
        let a = parse_one(gt_str)?;
        Some((a, a, false))
    }
}

#[derive(Clone)]
struct ParsedVar {
    contig_id: u16,
    variant: EvalVariant,
    ref_hash: u64,
}

#[derive(Default)]
struct ParseSliceOut {
    vars: Vec<(u32, ParsedVar)>,
    body_lines: u32,
    skipped_problematic: usize,
    raw_passed_count: usize,
    outside_eval_count: usize,
}

struct StreamParseResult {
    by_contig: Vec<Vec<ParsedVar>>,
    total_body_lines: usize,
    skipped_parse: usize,
    raw_passed: usize,
    outside_eval: usize,
}

/// Stream-parse `.vcf` or `.vcf.gz` using bounded-memory BGZF batches (~4–16 MiB) and parallel
/// worker threads, keeping only compact `EvalVariant` + `ref_hash` + `file_line_idx`.
#[allow(clippy::too_many_arguments)]
fn stream_parse_vcf(
    path: &Path,
    contig_map: &HashMap<String, u16>,
    num_contigs: usize,
    sample_opt: Option<&str>,
    eval_bed: Option<&BedMap>,
    restrict_bed: Option<&BedMap>,
    score_mode: ScoreMode<'_>,
    is_baseline: bool,
    all_records: bool,
    threads: usize,
) -> Result<StreamParseResult, String> {
    let raw_bytes = fs::read(path).map_err(|e| format!("{}: {}", path.display(), e))?;
    let mut carry: Vec<u8> = Vec::with_capacity(8192);
    let mut in_header = true;
    let mut sample_idx: usize = 0;
    let mut total_body_lines: usize = 0;
    let mut by_contig: Vec<Vec<ParsedVar>> = vec![Vec::new(); num_contigs];
    let mut skipped_parse: usize = 0;
    let mut raw_passed: usize = 0;
    let mut outside_eval: usize = 0;

    let mut process_batch = |batch: &[u8]| -> Result<(), String> {
        let mut body_start = 0usize;
        if in_header {
            let mut p = 0usize;
            while p < batch.len() {
                let rel_nl = batch[p..]
                    .iter()
                    .position(|&b| b == b'\n')
                    .map_or(batch.len() - p, |k| k + 1);
                let line = &batch[p..p + rel_nl];
                if !line.starts_with(b"#") {
                    in_header = false;
                    body_start = p;
                    break;
                }
                if line.starts_with(b"#CHROM") {
                    let hdr_str = std::str::from_utf8(line)
                        .map_err(|_| format!("{}: non-UTF8 #CHROM header", path.display()))?
                        .trim_end_matches(['\r', '\n']);
                    let cols: Vec<&str> = hdr_str.split('\t').collect();
                    if cols.len() < 10 {
                        return Err(format!("{}: #CHROM has no sample column", path.display()));
                    }
                    if let Some(sname) = sample_opt {
                        sample_idx = cols[9..]
                            .iter()
                            .position(|&c| c == sname)
                            .ok_or_else(|| format!("{}: sample `{}` not found", path.display(), sname))?;
                    }
                }
                p += rel_nl;
                body_start = p;
            }
            if in_header {
                return Ok(());
            }
        }
        let body = &batch[body_start..];
        if body.is_empty() {
            return Ok(());
        }
        let target = (body.len() / (threads.max(1) * 2)).max(64 * 1024);
        let slices = split_newline_chunks(body, target);
        let slice_outs: Vec<ParseSliceOut> = par_map_ordered(&slices, threads, |&(cs, ce)| {
            let mut out = ParseSliceOut::default();
            let slice = &body[cs..ce];
            let mut p = 0usize;
            let mut cur_chrom = String::new();
            let mut cur_cid: Option<u16> = None;

            while p < slice.len() {
                let nl = slice[p..]
                    .iter()
                    .position(|&b| b == b'\n')
                    .map_or(slice.len() - p, |k| k + 1);
                let mut ln = &slice[p..p + nl];
                p += nl;
                while ln.last().is_some_and(|&b| b == b'\n' || b == b'\r') {
                    ln = &ln[..ln.len() - 1];
                }
                if ln.is_empty() || ln[0] == b'#' {
                    continue;
                }
                let local_line_idx = out.body_lines;
                out.body_lines += 1;

                let Ok(s) = std::str::from_utf8(ln) else {
                    out.skipped_problematic += 1;
                    continue;
                };
                let mut cols = s.split('\t');
                let Some(chrom) = cols.next() else { continue };
                let Some(pos_s) = cols.next() else { continue };
                let Some(_id) = cols.next() else { continue };
                let Some(ref_s) = cols.next() else { continue };
                let Some(alt_s) = cols.next() else { continue };
                let Some(qual_s) = cols.next() else { continue };
                let Some(filter_s) = cols.next() else { continue };
                let Some(info_s) = cols.next() else { continue };
                let Some(fmt_s) = cols.next() else { continue };

                if !all_records && filter_s != "PASS" && filter_s != "." {
                    continue;
                }
                if chrom != cur_chrom {
                    cur_chrom.clear();
                    cur_chrom.push_str(chrom);
                    cur_cid = contig_map.get(chrom).copied();
                }
                let Some(cid) = cur_cid else { continue };

                let Ok(pos1) = pos_s.parse::<u32>() else {
                    out.skipped_problematic += 1;
                    continue;
                };
                if pos1 == 0 {
                    out.skipped_problematic += 1;
                    continue;
                }
                let pos0 = pos1 - 1;

                let sample_col = cols.nth(sample_idx).unwrap_or("");
                if sample_col.is_empty() {
                    out.skipped_problematic += 1;
                    continue;
                }
                let mut gt_idx_in_fmt = None;
                let mut ps_idx_in_fmt = None;
                let mut tag_idx_in_fmt = None;
                let target_fmt_tag = match score_mode {
                    ScoreMode::FormatTag(t) => Some(t),
                    _ => None,
                };
                for (k, tag) in fmt_s.split(':').enumerate() {
                    if tag == "GT" {
                        gt_idx_in_fmt = Some(k);
                    }
                    if tag == "PS" {
                        ps_idx_in_fmt = Some(k);
                    }
                    if target_fmt_tag == Some(tag) {
                        tag_idx_in_fmt = Some(k);
                    }
                }
                let gt_str = if gt_idx_in_fmt == Some(0) {
                    sample_col.split(':').next().unwrap_or(".")
                } else if let Some(gi) = gt_idx_in_fmt {
                    sample_col.split(':').nth(gi).unwrap_or(".")
                } else {
                    continue;
                };
                let Some((a0_opt, a1_opt, phased)) = parse_gt_indices(gt_str) else {
                    continue;
                };
                let a0 = a0_opt.unwrap_or(0);
                let a1 = a1_opt.unwrap_or(0);
                if a0 == 0 && a1 == 0 {
                    continue;
                }
                let phase_set = if phased {
                    ps_idx_in_fmt.and_then(|pi| {
                        sample_col
                            .split(':')
                            .nth(pi)
                            .filter(|&v| v != ".")
                            .and_then(|v| v.parse::<u32>().ok())
                    })
                } else {
                    None
                };

                let ref_upper = ref_s.to_ascii_uppercase();
                let ref_bytes = ref_upper.as_bytes();
                if !is_valid_acgt(ref_bytes) {
                    out.skipped_problematic += 1;
                    continue;
                }
                let ref_hash = fnv1a_upper(ref_bytes);

                let alts: Vec<&str> = alt_s.split(',').collect();
                enum ParsedAlt {
                    Ref,
                    SpanningDel,
                    Seq(Vec<u8>),
                }
                let get_alt = |idx: usize| -> Option<ParsedAlt> {
                    if idx == 0 {
                        return Some(ParsedAlt::Ref);
                    }
                    let raw_a = alts.get(idx - 1)?;
                    if *raw_a == "*" {
                        return Some(ParsedAlt::SpanningDel);
                    }
                    let up = raw_a.to_ascii_uppercase();
                    if is_valid_acgt(up.as_bytes()) {
                        Some(ParsedAlt::Seq(up.into_bytes()))
                    } else {
                        None
                    }
                };
                let Some(pa0) = get_alt(a0) else {
                    out.skipped_problematic += 1;
                    continue;
                };
                let pa1 = if a1 == a0 {
                    match &pa0 {
                        ParsedAlt::Ref => ParsedAlt::Ref,
                        ParsedAlt::SpanningDel => ParsedAlt::SpanningDel,
                        ParsedAlt::Seq(v) => ParsedAlt::Seq(v.clone()),
                    }
                } else {
                    match get_alt(a1) {
                        Some(v) => v,
                        None => {
                            out.skipped_problematic += 1;
                            continue;
                        }
                    }
                };
                let roc_star_excluded = matches!(pa0, ParsedAlt::SpanningDel)
                    || matches!(pa1, ParsedAlt::SpanningDel);
                let alt0 = match pa0 {
                    ParsedAlt::Seq(v) => Some(v),
                    ParsedAlt::Ref | ParsedAlt::SpanningDel => None,
                };
                let alt1 = match pa1 {
                    ParsedAlt::Seq(v) => Some(v),
                    ParsedAlt::Ref | ParsedAlt::SpanningDel => None,
                };

                // Longest common prefix shared by REF and all selected non-`*` concrete alleles.
                let mut lcp_len = ref_bytes.len();
                for a in [alt0.as_deref(), alt1.as_deref()].into_iter().flatten() {
                    let lim = lcp_len.min(a.len());
                    let mut k = 0usize;
                    while k < lim && ref_bytes[k] == a[k] {
                        k += 1;
                    }
                    lcp_len = k;
                }
                let prefix_trimmed_start = pos0 + lcp_len as u32;

                let (gt, het_hap) = match (alt0, alt1) {
                    (Some(x), None) => (Genotype::Het(trim_allele(pos0, ref_bytes, &x)), 0u8),
                    (None, Some(x)) => (Genotype::Het(trim_allele(pos0, ref_bytes, &x)), 1u8),
                    (Some(x), Some(y)) if a0 == a1 || x == y => {
                        (Genotype::HomAlt(trim_allele(pos0, ref_bytes, &x)), 0u8)
                    }
                    (Some(x), Some(y)) => (
                        Genotype::Compound(
                            trim_allele(pos0, ref_bytes, &x),
                            trim_allele(pos0, ref_bytes, &y),
                        ),
                        0u8,
                    ),
                    // Includes 0/1 or 1/1 selecting only `*` (matching RTG Tools 3.13 skip behavior).
                    (None, None) => continue,
                };

                let (ev_start, ev_end) = match &gt {
                    Genotype::Het(a) | Genotype::HomAlt(a) => (a.start, a.end),
                    Genotype::Compound(a, b) => (a.start.min(b.start), a.end.max(b.end)),
                };
                if let Some(rb) = restrict_bed {
                    if !rb.overlaps_padded(chrom, ev_start, ev_end, 0) {
                        continue;
                    }
                }
                if !is_baseline {
                    out.raw_passed_count += 1;
                }
                let in_eval = eval_bed.map_or(true, |eb| eb.overlaps_padded(chrom, ev_start, ev_end, 0));
                if !in_eval {
                    if is_baseline {
                        continue;
                    }
                    out.outside_eval_count += 1;
                    if let Some(eb) = eval_bed {
                        if !eb.overlaps_padded(chrom, ev_start, ev_end, 100) {
                            continue;
                        }
                    }
                }

                let score = if is_baseline {
                    None
                } else {
                    match score_mode {
                        ScoreMode::Qual => {
                            if qual_s == "." {
                                None
                            } else {
                                qual_s.parse::<f64>().ok().filter(|v| v.is_finite())
                            }
                        }
                        ScoreMode::FormatTag(_) => tag_idx_in_fmt.and_then(|ti| {
                            sample_col
                                .split(':')
                                .nth(ti)
                                .filter(|&v| v != ".")
                                .and_then(|v| v.parse::<f64>().ok())
                                .filter(|v| v.is_finite())
                        }),
                        ScoreMode::InfoTag(key) => info_s.split(';').find_map(|kv| {
                            let (k, v) = kv.split_once('=')?;
                            if k == key {
                                v.split(',')
                                    .next()?
                                    .parse::<f64>()
                                    .ok()
                                    .filter(|x| x.is_finite())
                            } else {
                                None
                            }
                        }),
                        ScoreMode::None => None,
                    }
                };

                let kind = classify_genotype(&gt);
                out.vars.push((
                    local_line_idx,
                    ParsedVar {
                        contig_id: cid,
                        variant: EvalVariant {
                            record_id: 0,
                            pos0,
                            ref_len: ref_bytes.len() as u32,
                            prefix_trimmed_start,
                            gt,
                            kind,
                            score,
                            in_eval_region: in_eval,
                            roc_star_excluded,
                            phased,
                            phase_set,
                            het_hap,
                        },
                        ref_hash,
                    },
                ));
            }
            out
        });

        for so in slice_outs {
            let line_base = total_body_lines as u32;
            total_body_lines += so.body_lines as usize;
            skipped_parse += so.skipped_problematic;
            raw_passed += so.raw_passed_count;
            outside_eval += so.outside_eval_count;
            for (local_idx, mut pv) in so.vars {
                pv.variant.record_id = line_base + local_idx;
                let cid = usize::from(pv.contig_id);
                by_contig[cid].push(pv);
            }
        }
        Ok(())
    };

    for_each_decompressed_chunk(&raw_bytes, threads, 256, |chunk| {
        if carry.is_empty() {
            if let Some(last_nl) = chunk.iter().rposition(|&b| b == b'\n') {
                let complete = &chunk[..last_nl + 1];
                process_batch(complete)?;
                carry.extend_from_slice(&chunk[last_nl + 1..]);
            } else {
                carry.extend_from_slice(chunk);
            }
        } else {
            carry.extend_from_slice(chunk);
            if let Some(last_nl) = carry.iter().rposition(|&b| b == b'\n') {
                let complete_len = last_nl + 1;
                process_batch(&carry[..complete_len])?;
                let rem_len = carry.len() - complete_len;
                carry.copy_within(complete_len.., 0);
                carry.truncate(rem_len);
            }
        }
        Ok(())
    })?;
    if !carry.is_empty() {
        process_batch(&carry)?;
    }

    for vec in &mut by_contig {
        vec.sort_by_key(|r| (r.variant.pos0, r.variant.record_id));
    }

    Ok(StreamParseResult {
        by_contig,
        total_body_lines,
        skipped_parse,
        raw_passed,
        outside_eval,
    })
}

/// Stream a compressed or plain VCF, emit `#` header lines to both `w1` and `w2`, and route body
/// line `line_idx` according to `tags[line_idx]` (`1 -> w1`, `2 -> w2`).
fn stream_split_vcf_outputs(
    in_path: &Path,
    tags: &[u8],
    out1: &Path,
    out2: &Path,
    threads: usize,
) -> Result<(), String> {
    let raw_bytes = fs::read(in_path).map_err(|e| format!("{}: {}", in_path.display(), e))?;
    let mut w1 = StreamingIndexedVcfWriter::new(out1, threads).map_err(|e| e.to_string())?;
    let mut w2 = StreamingIndexedVcfWriter::new(out2, threads).map_err(|e| e.to_string())?;
    let mut carry: Vec<u8> = Vec::with_capacity(8192);
    let mut line_idx: usize = 0;
    let mut buf1: Vec<u8> = Vec::with_capacity(1 << 20);
    let mut buf2: Vec<u8> = Vec::with_capacity(1 << 20);

    let mut route_batch = |batch: &[u8]| -> Result<(), String> {
        buf1.clear();
        buf2.clear();
        let mut p = 0usize;
        while p < batch.len() {
            let nl = batch[p..]
                .iter()
                .position(|&b| b == b'\n')
                .map_or(batch.len() - p, |k| k + 1);
            let ln = &batch[p..p + nl];
            p += nl;
            if ln.iter().all(|&b| b == b'\n' || b == b'\r') {
                continue;
            }
            if ln[0] == b'#' {
                buf1.extend_from_slice(ln);
                buf2.extend_from_slice(ln);
                continue;
            }
            let tag = tags.get(line_idx).copied().unwrap_or(0);
            line_idx += 1;
            if tag == 1 {
                buf1.extend_from_slice(ln);
            } else if tag == 2 {
                buf2.extend_from_slice(ln);
            }
        }
        if !buf1.is_empty() {
            w1.write_bytes(&buf1).map_err(|e| e.to_string())?;
        }
        if !buf2.is_empty() {
            w2.write_bytes(&buf2).map_err(|e| e.to_string())?;
        }
        Ok(())
    };

    for_each_decompressed_chunk(&raw_bytes, threads, 256, |chunk| {
        if carry.is_empty() {
            if let Some(last_nl) = chunk.iter().rposition(|&b| b == b'\n') {
                route_batch(&chunk[..last_nl + 1])?;
                carry.extend_from_slice(&chunk[last_nl + 1..]);
            } else {
                carry.extend_from_slice(chunk);
            }
        } else {
            carry.extend_from_slice(chunk);
            if let Some(last_nl) = carry.iter().rposition(|&b| b == b'\n') {
                let complete_len = last_nl + 1;
                route_batch(&carry[..complete_len])?;
                let rem_len = carry.len() - complete_len;
                carry.copy_within(complete_len.., 0);
                carry.truncate(rem_len);
            }
        }
        Ok(())
    })?;
    if !carry.is_empty() {
        route_batch(&carry)?;
    }

    w1.finish().map_err(|e| e.to_string())?;
    w2.finish().map_err(|e| e.to_string())?;
    Ok(())
}

fn format_roc_tsv(
    cmdline: &str,
    selection: &str,
    score_field: &str,
    total_base: f64,
    total_calls: f64,
    rows: &[RocPoint],
) -> String {
    let mut s = String::with_capacity(4096);
    let _ = writeln!(
        s,
        concat!("#Version OSH-vcfeval ", env!("CARGO_PKG_VERSION"), ", ROC output 1.2")
    );
    let _ = writeln!(s, "#CL {}", cmdline);
    let _ = writeln!(s, "#selection: {}", selection);
    let _ = writeln!(s, "#total baseline variants: {:.0}", total_base);
    let _ = writeln!(s, "#total call variants: {:.0}", total_calls);
    let _ = writeln!(s, "#score field: {}", score_field);
    let _ = writeln!(
        s,
        "#score\ttrue_positives_baseline\tfalse_positives\ttrue_positives_call\tfalse_negatives\tprecision\tsensitivity\tf_measure"
    );
    for r in rows {
        if let Some(t) = r.threshold {
            let _ = writeln!(
                s,
                "{:.3}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.4}\t{:.4}\t{:.4}",
                t, r.tp_base, r.fp, r.tp_call, r.fn_count, r.precision, r.sensitivity, r.f1
            );
        }
    }
    s
}

fn build_roc_curve_from_accum(
    global_roc: &HashMap<u64, RocAccum>,
    total_base: f64,
    kind: Option<VarKind>,
    scale_factor: f64,
) -> (Vec<RocPoint>, RocPoint, RocPoint) {
    let mut scored: Vec<(f64, RocAccum)> = Vec::with_capacity(global_roc.len());
    let mut unscored = RocAccum::default();
    for (&bits, &acc) in global_roc {
        let sc = f64::from_bits(bits);
        if sc.is_finite() {
            scored.push((sc, acc));
        } else {
            unscored.merge(&acc);
        }
    }
    scored.sort_by(|a, b| b.0.total_cmp(&a.0));

    let add_acc = |acc: &RocAccum, tp_b: &mut f64, tp_c: &mut f64, fp: &mut f64| match kind {
        None => {
            *tp_b += acc.tp_base_all;
            *tp_c += acc.tp_call_all;
            *fp += acc.fp_all;
        }
        Some(VarKind::Snp) => {
            *tp_b += acc.tp_base_snp_raw * scale_factor;
            *tp_c += acc.tp_call_snp;
            *fp += acc.fp_snp;
        }
        Some(VarKind::Indel) => {
            *tp_b += acc.tp_base_indel_raw * scale_factor;
            *tp_c += acc.tp_call_indel;
            *fp += acc.fp_indel;
        }
        Some(VarKind::Mnp) => {}
    };

    let mut rows = Vec::with_capacity(scored.len());
    let mut cum_tp_b = 0.0f64;
    let mut cum_tp_c = 0.0f64;
    let mut cum_fp = 0.0f64;
    let mut i = 0usize;
    while i < scored.len() {
        let thr = scored[i].0;
        while i < scored.len() && scored[i].0.total_cmp(&thr) == std::cmp::Ordering::Equal {
            add_acc(&scored[i].1, &mut cum_tp_b, &mut cum_tp_c, &mut cum_fp);
            i += 1;
        }
        rows.push(RocPoint::from_counts(
            Some(thr),
            cum_tp_b,
            cum_fp,
            cum_tp_c,
            total_base,
        ));
    }
    add_acc(&unscored, &mut cum_tp_b, &mut cum_tp_c, &mut cum_fp);

    let all_pt = RocPoint::from_counts(None, cum_tp_b, cum_fp, cum_tp_c, total_base);
    let best_pt = rows
        .iter()
        .max_by(|a, b| a.f1.total_cmp(&b.f1))
        .cloned()
        .unwrap_or_else(|| all_pt.clone());
    (rows, best_pt, all_pt)
}

/// Evaluate `calls` against `baseline` using diploid haplotype-equivalence replay and write
/// RTG-compatible outputs into `cfg.output`.
pub fn evaluate_vcfs(cfg: &VcfevalConfig) -> Result<VcfevalReport, String> {
    let t_wall0 = Instant::now();
    if cfg.output.exists() {
        return Err(format!(
            "output directory `{}` already exists",
            cfg.output.display()
        ));
    }

    let threads = cfg.threads.max(1);
    let t0 = Instant::now();
    let eval_bed = cfg
        .evaluation_regions
        .as_deref()
        .map(BedMap::from_path)
        .transpose()?;
    let restrict_bed = cfg
        .bed_regions
        .as_deref()
        .map(BedMap::from_path)
        .transpose()?;

    let mut ref_source = RefSource::open(&cfg.template)?;
    let num_contigs = ref_source.contig_order().len();
    let contig_map: HashMap<String, u16> = ref_source
        .contig_order()
        .iter()
        .enumerate()
        .map(|(i, n)| (n.clone(), i as u16))
        .collect();

    let mut base_parsed = stream_parse_vcf(
        &cfg.baseline,
        &contig_map,
        num_contigs,
        cfg.base_sample.as_deref(),
        eval_bed.as_ref(),
        restrict_bed.as_ref(),
        ScoreMode::None,
        true,
        cfg.all_records,
        threads,
    )?;
    let score_mode = parse_score_mode(&cfg.score_field);
    let mut call_parsed = stream_parse_vcf(
        &cfg.calls,
        &contig_map,
        num_contigs,
        cfg.call_sample.as_deref(),
        eval_bed.as_ref(),
        restrict_bed.as_ref(),
        score_mode,
        false,
        cfg.all_records,
        threads,
    )?;
    let parse_s = t0.elapsed().as_secs_f64();

    let mut skipped_baseline = base_parsed.skipped_parse;
    let mut skipped_calls = call_parsed.skipped_parse;
    let mut calls_outside_eval = call_parsed.outside_eval;
    let mut calls_raw_passed = call_parsed.raw_passed;

    let mut base_line_tags = if cfg.write_vcf_outputs {
        vec![0u8; base_parsed.total_body_lines]
    } else {
        Vec::new()
    };
    let mut call_line_tags = if cfg.write_vcf_outputs {
        vec![0u8; call_parsed.total_body_lines]
    } else {
        Vec::new()
    };

    let mut global_roc: HashMap<u64, RocAccum> = HashMap::new();
    let mut total_baseline = 0usize;
    let mut total_baseline_snp = 0usize;
    let mut total_baseline_indel = 0usize;
    let mut tp_base_snp_exact = 0usize;
    let mut tp_base_indel_exact = 0usize;
    let mut total_calls = 0usize;
    let mut total_calls_snp = 0usize;
    let mut total_calls_indel = 0usize;
    let mut too_complex_regions = 0usize;
    let mut max_path_complexity = 0usize;
    let mut ref_s = 0.0f64;
    let mut eval_s = 0.0f64;

    // Pass 2: process one contig at a time, loading ONLY that contig's reference sequence and
    // freeing it immediately after all its islands finish.
    for cid in 0..num_contigs {
        let mut b_raw_vec = std::mem::take(&mut base_parsed.by_contig[cid]);
        let mut c_raw_vec = std::mem::take(&mut call_parsed.by_contig[cid]);
        if b_raw_vec.is_empty() && c_raw_vec.is_empty() {
            continue;
        }

        let t_ref0 = Instant::now();
        let ref_seq = ref_source.take_contig(cid)?;
        ref_s += t_ref0.elapsed().as_secs_f64();

        let t_ev0 = Instant::now();
        // Validate REF slice hashes now that `ref_seq` is loaded, moving compact `EvalVariant`s.
        let mut base_vars: Vec<EvalVariant> = Vec::with_capacity(b_raw_vec.len());
        let mut base_file_lines: Vec<u32> = Vec::with_capacity(b_raw_vec.len());
        for pv in b_raw_vec.drain(..) {
            let s = pv.variant.pos0 as usize;
            let e = s + pv.variant.ref_len as usize;
            if e > ref_seq.len() || fnv1a_upper(&ref_seq[s..e]) != pv.ref_hash {
                skipped_baseline += 1;
                continue;
            }
            let file_idx = pv.variant.record_id;
            let mut v = pv.variant;
            v.record_id = base_vars.len() as u32;
            base_file_lines.push(file_idx);
            base_vars.push(v);
        }

        let mut call_vars: Vec<EvalVariant> = Vec::with_capacity(c_raw_vec.len());
        let mut call_file_lines: Vec<u32> = Vec::with_capacity(c_raw_vec.len());
        for pv in c_raw_vec.drain(..) {
            let s = pv.variant.pos0 as usize;
            let e = s + pv.variant.ref_len as usize;
            if e > ref_seq.len() || fnv1a_upper(&ref_seq[s..e]) != pv.ref_hash {
                skipped_calls += 1;
                if pv.variant.in_eval_region {
                    calls_raw_passed = calls_raw_passed.saturating_sub(1);
                } else {
                    calls_raw_passed = calls_raw_passed.saturating_sub(1);
                    calls_outside_eval = calls_outside_eval.saturating_sub(1);
                }
                continue;
            }
            let file_idx = pv.variant.record_id;
            let mut v = pv.variant;
            v.record_id = call_vars.len() as u32;
            call_file_lines.push(file_idx);
            call_vars.push(v);
        }

        let islands: Vec<IslandSpan> = partition_islands(&base_vars, &call_vars, &ref_seq);
        let batch_size = (islands.len() / (threads * 16).max(1)).clamp(64, 512);
        let batch_ranges: Vec<(usize, usize)> = if islands.is_empty() {
            Vec::new()
        } else {
            (0..islands.len())
                .step_by(batch_size)
                .map(|s| (s, (s + batch_size).min(islands.len())))
                .collect()
        };

        struct BatchOut {
            results: Vec<IslandEvalResult>,
            roc: HashMap<u64, RocAccum>,
        }

        let batches = par_map_ordered(&batch_ranges, threads, |&(bs, be)| {
            let mut results = Vec::with_capacity(be - bs);
            let mut roc: HashMap<u64, RocAccum> = HashMap::new();
            for isl in &islands[bs..be] {
                let mut r = evaluate_island(
                    &base_vars[isl.base_range.0..isl.base_range.1],
                    &call_vars[isl.call_range.0..isl.call_range.1],
                    &ref_seq,
                    isl.ref_start,
                    isl.ref_end,
                    cfg.squash_ploidy,
                    cfg.phase_strict,
                    cfg.ref_overlap,
                    cfg.max_paths,
                );
                for d in r.roc_deltas.drain(..) {
                    roc.entry(d.score.to_bits()).or_default().add_delta(&d);
                }
                results.push(r);
            }
            BatchOut { results, roc }
        });

        let mut base_tp_mask = vec![false; base_vars.len()];
        let mut base_fn_mask = vec![false; base_vars.len()];
        let mut base_excl_mask = vec![false; base_vars.len()];
        let mut call_tp_mask = vec![false; call_vars.len()];
        let mut call_fp_mask = vec![false; call_vars.len()];

        for b in batches {
            for (k, v) in b.roc {
                global_roc.entry(k).or_default().merge(&v);
            }
            for r in b.results {
                max_path_complexity = max_path_complexity.max(r.max_complexity);
                if r.too_complex_region.is_some() {
                    too_complex_regions += 1;
                }
                for id in r.base_matched_ids {
                    base_tp_mask[id as usize] = true;
                }
                for id in r.base_fn_ids {
                    base_fn_mask[id as usize] = true;
                }
                for id in r.excluded_base_ids {
                    base_excl_mask[id as usize] = true;
                }
                for id in r.call_tp_ids {
                    call_tp_mask[id as usize] = true;
                }
                for id in r.call_fp_ids {
                    call_fp_mask[id as usize] = true;
                }
            }
        }

        for (bi, bv) in base_vars.iter().enumerate() {
            if !bv.in_eval_region || base_excl_mask[bi] {
                continue;
            }
            total_baseline += 1;
            if !bv.roc_star_excluded {
                match bv.kind {
                    VarKind::Snp => {
                        total_baseline_snp += 1;
                        if base_tp_mask[bi] {
                            tp_base_snp_exact += 1;
                        }
                    }
                    VarKind::Indel => {
                        total_baseline_indel += 1;
                        if base_tp_mask[bi] {
                            tp_base_indel_exact += 1;
                        }
                    }
                    VarKind::Mnp => {}
                }
            }
            if cfg.write_vcf_outputs {
                let fl = base_file_lines[bi] as usize;
                base_line_tags[fl] = if base_tp_mask[bi] {
                    1
                } else if base_fn_mask[bi] {
                    2
                } else {
                    0
                };
            }
        }
        for (ki, cv) in call_vars.iter().enumerate() {
            if !cv.in_eval_region {
                continue;
            }
            if !call_tp_mask[ki] && !call_fp_mask[ki] {
                continue;
            }
            total_calls += 1;
            if !cv.roc_star_excluded {
                match cv.kind {
                    VarKind::Snp => total_calls_snp += 1,
                    VarKind::Indel => total_calls_indel += 1,
                    VarKind::Mnp => {}
                }
            }
            if cfg.write_vcf_outputs {
                let fl = call_file_lines[ki] as usize;
                call_line_tags[fl] = if call_tp_mask[ki] { 1 } else { 2 };
            }
        }
        eval_s += t_ev0.elapsed().as_secs_f64();
    }

    let t_roc0 = Instant::now();
    let raw_snp_tp_b_sum: f64 = global_roc.values().map(|v| v.tp_base_snp_raw).sum();
    let raw_indel_tp_b_sum: f64 = global_roc.values().map(|v| v.tp_base_indel_raw).sum();
    let snp_bias_factor = if raw_snp_tp_b_sum > 0.0 {
        tp_base_snp_exact as f64 / raw_snp_tp_b_sum
    } else {
        1.0
    };
    let indel_bias_factor = if raw_indel_tp_b_sum > 0.0 {
        tp_base_indel_exact as f64 / raw_indel_tp_b_sum
    } else {
        1.0
    };

    let (weighted_rows, weighted_best, weighted_all) =
        build_roc_curve_from_accum(&global_roc, total_baseline as f64, None, 1.0);
    let (snp_rows, snp_best, snp_all) = if cfg.roc_snp {
        let (r, b, a) = build_roc_curve_from_accum(
            &global_roc,
            total_baseline_snp as f64,
            Some(VarKind::Snp),
            snp_bias_factor,
        );
        (Some(r), Some(b), Some(a))
    } else {
        (None, None, None)
    };
    let (indel_rows, indel_best, indel_all) = if cfg.roc_indel {
        let (r, b, a) = build_roc_curve_from_accum(
            &global_roc,
            total_baseline_indel as f64,
            Some(VarKind::Indel),
            indel_bias_factor,
        );
        (Some(r), Some(b), Some(a))
    } else {
        (None, None, None)
    };
    eval_s += t_roc0.elapsed().as_secs_f64();

    // Pass 3: write summary, ROCs, and streaming indexed output VCFs atomically.
    let t_out0 = Instant::now();
    let parent = cfg
        .output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    fs::create_dir_all(parent).map_err(|e| format!("{}: {}", parent.display(), e))?;
    let mut attempt = 0u32;
    let temp_dir = loop {
        let cand = parent.join(format!(".osh-vcfeval-{}-{attempt}.pending", std::process::id()));
        match fs::create_dir(&cand) {
            Ok(()) => break cand,
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => attempt += 1,
            Err(e) => return Err(format!("{}: {}", cand.display(), e)),
        }
    };

    let mut summary_txt = String::with_capacity(512);
    let _ = writeln!(
        summary_txt,
        "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure"
    );
    let _ = writeln!(summary_txt, "{}", "-".repeat(100));
    let fmt_sum_row = |buf: &mut String, pt: &RocPoint| {
        let tstr = pt
            .threshold
            .map_or_else(|| "None".to_string(), |v| format!("{:.3}", v));
        let _ = writeln!(
            buf,
            "{:>9}  {:>17.0}  {:>13.0}  {:>9.0}  {:>9.0}  {:>9.4}  {:>11.4}  {:>9.4}",
            tstr, pt.tp_base, pt.tp_call, pt.fp, pt.fn_count, pt.precision, pt.sensitivity, pt.f1
        );
    };
    fmt_sum_row(&mut summary_txt, &weighted_best);
    fmt_sum_row(&mut summary_txt, &weighted_all);
    fs::write(temp_dir.join("summary.txt"), &summary_txt).map_err(|e| e.to_string())?;

    let w_roc_str = format_roc_tsv(
        &cfg.cmdline,
        "ALL",
        &cfg.score_field,
        total_baseline as f64,
        total_calls as f64,
        &weighted_rows,
    );
    let w_roc_gz = compress_bgzf(w_roc_str.as_bytes(), threads);
    fs::write(temp_dir.join("weighted_roc.tsv.gz"), &w_roc_gz).map_err(|e| e.to_string())?;

    if let Some(rows) = &snp_rows {
        let s_str = format_roc_tsv(
            &cfg.cmdline,
            "SNP (baseline rescaled)",
            &cfg.score_field,
            total_baseline_snp as f64,
            total_calls_snp as f64,
            rows,
        );
        fs::write(
            temp_dir.join("snp_roc.tsv.gz"),
            compress_bgzf(s_str.as_bytes(), threads),
        )
        .map_err(|e| e.to_string())?;
    }
    if let Some(rows) = &indel_rows {
        let i_str = format_roc_tsv(
            &cfg.cmdline,
            "INDEL (baseline rescaled)",
            &cfg.score_field,
            total_baseline_indel as f64,
            total_calls_indel as f64,
            rows,
        );
        fs::write(
            temp_dir.join("indel_roc.tsv.gz"),
            compress_bgzf(i_str.as_bytes(), threads),
        )
        .map_err(|e| e.to_string())?;
    }

    if cfg.write_vcf_outputs {
        stream_split_vcf_outputs(
            &cfg.calls,
            &call_line_tags,
            &temp_dir.join("tp.vcf.gz"),
            &temp_dir.join("fp.vcf.gz"),
            threads,
        )?;
        stream_split_vcf_outputs(
            &cfg.baseline,
            &base_line_tags,
            &temp_dir.join("tp-baseline.vcf.gz"),
            &temp_dir.join("fn.vcf.gz"),
            threads,
        )?;
    }

    let output_s = t_out0.elapsed().as_secs_f64();
    let wall_s = t_wall0.elapsed().as_secs_f64();

    let report = VcfevalReport {
        total_baseline,
        total_calls,
        calls_outside_eval,
        calls_raw_passed,
        skipped_baseline,
        skipped_calls,
        too_complex_regions,
        max_path_complexity,
        weighted_best: weighted_best.clone(),
        weighted_all: weighted_all.clone(),
        snp_all: snp_all.clone(),
        snp_best: snp_best.clone(),
        indel_all: indel_all.clone(),
        indel_best: indel_best.clone(),
        snp_bias_factor,
        indel_bias_factor,
        parse_s,
        ref_s,
        eval_s,
        output_s,
        wall_s,
    };

    let fmt_opt_pt = |pt: &Option<RocPoint>| -> String {
        match pt {
            None => "null".to_string(),
            Some(p) => format!(
                "{{\"threshold\":{},\"tp_base\":{:.2},\"tp_call\":{:.2},\"fp\":{:.2},\"fn\":{:.2},\"precision\":{:.6},\"recall\":{:.6},\"f1\":{:.6}}}",
                p.threshold
                    .map_or_else(|| "null".to_string(), |v| format!("{:.3}", v)),
                p.tp_base,
                p.tp_call,
                p.fp,
                p.fn_count,
                p.precision,
                p.sensitivity,
                p.f1
            ),
        }
    };
    let summary_sha = sha256_hex(summary_txt.as_bytes());
    let wroc_sha = sha256_hex(&w_roc_gz);
    let metrics_json = format!(
        "{{\n  \"tool\": \"osh-vcfeval\",\n  \"provenance\": \"Measured\",\n  \"threads\": {},\n  \"squash_ploidy\": {},\n  \"phase_strict\": {},\n  \"ref_overlap\": {},\n  \"total_baseline\": {},\n  \"total_calls\": {},\n  \"calls_outside_eval\": {},\n  \"calls_raw_passed\": {},\n  \"skipped_baseline\": {},\n  \"skipped_calls\": {},\n  \"too_complex_regions\": {},\n  \"max_path_complexity\": {},\n  \"snp_bias_factor\": {:.12},\n  \"indel_bias_factor\": {:.12},\n  \"weighted_all\": {},\n  \"weighted_best\": {},\n  \"snp_all\": {},\n  \"snp_best\": {},\n  \"indel_all\": {},\n  \"indel_best\": {},\n  \"seconds\": {{\"parse\": {:.4}, \"ref\": {:.4}, \"eval\": {:.4}, \"output\": {:.4}, \"wall\": {:.4}}},\n  \"sha256\": {{\"summary_txt\": \"{}\", \"weighted_roc_tsv_gz\": \"{}\"}}\n}}\n",
        threads,
        cfg.squash_ploidy,
        cfg.phase_strict,
        cfg.ref_overlap,
        total_baseline,
        total_calls,
        calls_outside_eval,
        calls_raw_passed,
        skipped_baseline,
        skipped_calls,
        too_complex_regions,
        max_path_complexity,
        snp_bias_factor,
        indel_bias_factor,
        fmt_opt_pt(&Some(weighted_all)),
        fmt_opt_pt(&Some(weighted_best)),
        fmt_opt_pt(&snp_all),
        fmt_opt_pt(&snp_best),
        fmt_opt_pt(&indel_all),
        fmt_opt_pt(&indel_best),
        parse_s,
        ref_s,
        eval_s,
        output_s,
        wall_s,
        summary_sha,
        wroc_sha
    );
    fs::write(temp_dir.join("metrics.json"), metrics_json).map_err(|e| e.to_string())?;
    fs::rename(&temp_dir, &cfg.output).map_err(|e| e.to_string())?;

    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ref_source_handles_bgzf_fasta_with_fai() {
        let dir = std::env::temp_dir().join(format!(
            "osh_vcfeval_bgzf_fai_test_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let fa_gz = dir.join("ref.fa.gz");
        let fai = dir.join("ref.fa.gz.fai");
        let seq = "ACGT".repeat(64); // 256 bp
        let fasta_plain = format!(">chr1\n{}\n", seq);
        let compressed = compress_bgzf(fasta_plain.as_bytes(), 6);
        fs::write(&fa_gz, &compressed).unwrap();
        // Deliberately supply a plain-text-style `.fai` alongside BGZF `.fa.gz`
        // (and an empty `.gzi` stub), matching the regression case reported in review V4.
        fs::write(&fai, "chr1\t256\t6\t256\t257\n").unwrap();
        fs::write(dir.join("ref.fa.gz.gzi"), [0u8; 8]).unwrap();

        let mut src = RefSource::open(&fa_gz).expect("BGZF + .fai should fall back to decompression");
        assert_eq!(src.contig_order(), &["chr1".to_string()]);
        let loaded = src.take_contig(0).expect("take chr1");
        assert_eq!(loaded.as_slice(), seq.as_bytes());

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn format_roc_tsv_uses_cargo_pkg_version() {
        let out = format_roc_tsv("osh-vcfeval -T 4", "all", "QUAL", 10.0, 10.0, &[]);
        let expected = format!(
            "#Version OSH-vcfeval {}, ROC output 1.2",
            env!("CARGO_PKG_VERSION")
        );
        assert!(out.lines().next() == Some(expected.as_str()));
        assert_eq!(env!("CARGO_PKG_VERSION"), "1.1.0");
    }
}
