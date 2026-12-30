#![forbid(unsafe_code)]

//! Cleary et al. (2015) diploid haplotype-equivalence replay engine (`#![forbid(unsafe_code)]`).
//!
//! Synchronizes two baseline haplotypes `(B1, B2)` and two call haplotypes `(C1, C2)` over a
//! reference interval in coordinate order using best-first search with prefix pruning,
//! tandem-repeat-aware coarse island splitting, sync-point deduplication, and RTG-compatible
//! path complexity limits.

use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};

/// Variant representation category used for RTG-compatible ROC subsetting.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum VarKind {
    Snp,
    Indel,
    Mnp,
}

impl VarKind {
    /// Returns true if this variant belongs to `--roc-subset snp` / `indel`.
    #[inline]
    pub fn matches_subset(self, want_snp: bool, want_indel: bool) -> bool {
        match self {
            VarKind::Snp => want_snp,
            VarKind::Indel => want_indel,
            VarKind::Mnp => false,
        }
    }
}

/// Compact stack-inline allele sequence (0 heap allocations for <= 22 bp edits, e.g. all SNPs
/// and >99% of indels), falling back to a boxed slice for longer insertions.
#[derive(Clone, Debug)]
pub enum AlleleSeq {
    Inline { len: u8, buf: [u8; 22] },
    Heap(Box<[u8]>),
}

impl AlleleSeq {
    #[inline]
    pub fn from_slice(s: &[u8]) -> Self {
        if s.len() <= 22 {
            let mut buf = [0u8; 22];
            buf[..s.len()].copy_from_slice(s);
            Self::Inline {
                len: s.len() as u8,
                buf,
            }
        } else {
            Self::Heap(s.to_vec().into_boxed_slice())
        }
    }

    #[inline]
    pub fn as_slice(&self) -> &[u8] {
        match self {
            Self::Inline { len, buf } => &buf[..usize::from(*len)],
            Self::Heap(b) => b,
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.as_slice().len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

impl PartialEq for AlleleSeq {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.as_slice() == other.as_slice()
    }
}

impl Eq for AlleleSeq {}

impl std::hash::Hash for AlleleSeq {
    #[inline]
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.as_slice().hash(state);
    }
}

/// Minimally trimmed allele replacement `[start, end) -> seq` in 0-based reference coordinates.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct TrimmedAllele {
    pub start: u32,
    pub end: u32,
    pub seq: AlleleSeq,
}

impl TrimmedAllele {
    #[inline]
    pub fn ref_len(&self) -> u32 {
        self.end - self.start
    }

    #[inline]
    pub fn alt_len(&self) -> usize {
        self.seq.len()
    }
}

/// Strip common suffix first, then common prefix so identical padded representations (including
/// homopolymer/tandem-repeat anchors) canonicalize to the same minimal edit span.
pub fn trim_allele(pos0: u32, ref_allele: &[u8], alt_allele: &[u8]) -> TrimmedAllele {
    let mut r_end = ref_allele.len();
    let mut a_end = alt_allele.len();
    while r_end > 0 && a_end > 0 && ref_allele[r_end - 1] == alt_allele[a_end - 1] {
        r_end -= 1;
        a_end -= 1;
    }
    let mut start_off = 0usize;
    while start_off < r_end && start_off < a_end && ref_allele[start_off] == alt_allele[start_off] {
        start_off += 1;
    }
    TrimmedAllele {
        start: pos0 + start_off as u32,
        end: pos0 + r_end as u32,
        seq: AlleleSeq::from_slice(&alt_allele[start_off..a_end]),
    }
}

/// Diploid genotype assignment of trimmed ALT alleles (`None` = reference allele).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Genotype {
    /// Heterozygous `0/1` or `0|1`
    Het(TrimmedAllele),
    /// Homozygous alternative `1/1` or `1|1`
    HomAlt(TrimmedAllele),
    /// Compound heterozygous `1/2` or `1|2`
    Compound(TrimmedAllele, TrimmedAllele),
}

impl Genotype {
    pub fn min_start(&self) -> u32 {
        match self {
            Genotype::Het(a) | Genotype::HomAlt(a) => a.start,
            Genotype::Compound(a, b) => a.start.min(b.start),
        }
    }

    pub fn max_end(&self) -> u32 {
        match self {
            Genotype::Het(a) | Genotype::HomAlt(a) => a.end,
            Genotype::Compound(a, b) => a.end.max(b.end),
        }
    }

    pub fn max_indel_shift(&self) -> u32 {
        match self {
            Genotype::Het(a) | Genotype::HomAlt(a) => {
                (a.ref_len() as isize - a.alt_len() as isize).unsigned_abs() as u32
            }
            Genotype::Compound(a, b) => {
                let da = (a.ref_len() as isize - a.alt_len() as isize).unsigned_abs() as u32;
                let db = (b.ref_len() as isize - b.alt_len() as isize).unsigned_abs() as u32;
                da.max(db)
            }
        }
    }
}

/// Classify variant representation matching RTG Tools `VariantType` for SNP/MNP/INDEL.
pub fn classify_genotype(gt: &Genotype) -> VarKind {
    let classify_one = |a: &TrimmedAllele| -> VarKind {
        let rl = a.ref_len() as usize;
        let al = a.alt_len();
        if rl == 1 && al == 1 {
            VarKind::Snp
        } else if rl == al && rl > 1 {
            VarKind::Mnp
        } else {
            VarKind::Indel
        }
    };
    match gt {
        Genotype::Het(a) | Genotype::HomAlt(a) => classify_one(a),
        Genotype::Compound(a, b) => {
            let ka = classify_one(a);
            let kb = classify_one(b);
            if ka == VarKind::Indel || kb == VarKind::Indel {
                VarKind::Indel
            } else if ka == VarKind::Mnp || kb == VarKind::Mnp {
                VarKind::Mnp
            } else {
                VarKind::Snp
            }
        }
    }
}

/// Compact variant record ready for haplotype replay on a single contig.
#[derive(Clone, Debug)]
pub struct EvalVariant {
    pub record_id: u32,
    pub pos0: u32,
    pub ref_len: u32,
    /// Leading-common-prefix-trimmed 0-based start (`pos0 + lcp(REF, selected ALTs)`).
    /// Used under default mode (`!ref_overlap`) to match RTG Tools 3.13 anchor-touching rules.
    pub prefix_trimmed_start: u32,
    pub gt: Genotype,
    pub kind: VarKind,
    pub score: Option<f64>,
    pub in_eval_region: bool,
    /// True when the selected genotype includes a VCF spanning-deletion (`*`) allele.
    /// Included in weighted replay/VCF outputs (treated as no-op on that haplotype, matching
    /// RTG Tools 3.13) and excluded from pure SNP/INDEL ROC subsets.
    pub roc_star_excluded: bool,
    /// True when GT uses the phased separator (`|`).
    pub phased: bool,
    /// Optional integer `PS` phase-set identifier (used only under `--phase-strict`).
    pub phase_set: Option<u32>,
    /// For phased `Het` genotypes: `0` when ALT is on haplotype 0 (`1|0`), `1` when on haplotype 1 (`0|1`).
    pub het_hap: u8,
}

impl EvalVariant {
    #[inline]
    pub fn min_start(&self) -> u32 {
        self.gt.min_start()
    }

    #[inline]
    pub fn max_end(&self) -> u32 {
        self.gt.max_end().max(self.pos0 + 1)
    }

    /// True if variant `other` has the exact same trimmed genotype at the exact same coordinates.
    #[inline]
    pub fn exact_diploid_eq(&self, other: &EvalVariant, squash_ploidy: bool) -> bool {
        if !squash_ploidy {
            match (&self.gt, &other.gt) {
                (Genotype::Het(a), Genotype::Het(b))
                | (Genotype::HomAlt(a), Genotype::HomAlt(b)) => a == b,
                (Genotype::Compound(a1, a2), Genotype::Compound(b1, b2)) => {
                    (a1 == b1 && a2 == b2) || (a1 == b2 && a2 == b1)
                }
                _ => false,
            }
        } else {
            match (&self.gt, &other.gt) {
                (Genotype::Het(a) | Genotype::HomAlt(a), Genotype::Het(b) | Genotype::HomAlt(b)) => {
                    a == b
                }
                _ => false,
            }
        }
    }
}

/// Coarse independent replay island over `[start, end)` on one contig.
#[derive(Clone, Debug)]
pub struct IslandSpan {
    pub base_range: (usize, usize),
    pub call_range: (usize, usize),
    pub ref_start: u32,
    pub ref_end: u32,
}

/// Compute how far right an indel can shift through tandem repeats of its edit period in `ref_seq`.
fn repeat_reach_right(end0: u32, gt: &Genotype, ref_seq: &[u8]) -> u32 {
    let shift = gt.max_indel_shift();
    let max_ext = 1500u32;
    let contig_len = ref_seq.len() as u32;
    if shift == 0 {
        return end0.min(contig_len);
    }
    let s = shift as usize;
    let lim = contig_len.min(end0.saturating_add(max_ext)) as usize;
    let mut p = end0 as usize;
    if p >= s {
        while p < lim && ref_seq[p] == ref_seq[p - s] {
            p += 1;
        }
    }
    // Also check pure-insertion motif repeat when ref_len == 0 (period = seq.len()).
    let ins_seq = match gt {
        Genotype::Het(a) | Genotype::HomAlt(a) if a.ref_len() == 0 && !a.seq.is_empty() => Some(a.seq.as_slice()),
        _ => None,
    };
    if let Some(motif) = ins_seq {
        let mut q = end0 as usize;
        let mlen = motif.len();
        while q < lim && ref_seq[q] == motif[(q - end0 as usize) % mlen] {
            q += 1;
        }
        p = p.max(q);
    }
    (p as u32).min(contig_len)
}

/// Compute how far left an indel or padded edit could extend through tandem repeats.
fn repeat_reach_left(start0: u32, gt: &Genotype, ref_seq: &[u8]) -> u32 {
    let shift = gt.max_indel_shift();
    if shift == 0 {
        return start0;
    }
    let s = shift as usize;
    let min_pos = start0.saturating_sub(1500) as usize;
    let mut p = start0 as usize;
    while p > min_pos && p + s - 1 < ref_seq.len() && ref_seq[p - 1] == ref_seq[p + s - 1] {
        p -= 1;
    }
    p as u32
}

/// Partition sorted `base` and `calls` variants into independent replay islands.
pub fn partition_islands(
    base: &[EvalVariant],
    calls: &[EvalVariant],
    ref_seq: &[u8],
) -> Vec<IslandSpan> {
    if base.is_empty() && calls.is_empty() {
        return Vec::new();
    }
    let contig_len = ref_seq.len() as u32;
    #[derive(Clone, Copy)]
    struct Item {
        reach_left: u32,
        reach_right: u32,
        is_base: bool,
        idx: usize,
    }

    let mut items = Vec::with_capacity(base.len() + calls.len());
    let mut bi = 0usize;
    let mut ci = 0usize;
    let make_item = |v: &EvalVariant, is_base: bool, idx: usize| {
        let s = v.min_start();
        let e = v.max_end();
        let rl = repeat_reach_left(s, &v.gt, ref_seq).saturating_sub(12);
        let rr = repeat_reach_right(e, &v.gt, ref_seq).saturating_add(16).min(contig_len);
        Item {
            reach_left: rl,
            reach_right: rr,
            is_base,
            idx,
        }
    };
    while bi < base.len() && ci < calls.len() {
        if base[bi].min_start() <= calls[ci].min_start() {
            items.push(make_item(&base[bi], true, bi));
            bi += 1;
        } else {
            items.push(make_item(&calls[ci], false, ci));
            ci += 1;
        }
    }
    while bi < base.len() {
        items.push(make_item(&base[bi], true, bi));
        bi += 1;
    }
    while ci < calls.len() {
        items.push(make_item(&calls[ci], false, ci));
        ci += 1;
    }

    let mut islands = Vec::new();
    let mut cur_b_start = 0usize;
    let mut cur_b_end = 0usize;
    let mut cur_c_start = 0usize;
    let mut cur_c_end = 0usize;
    let mut cur_ref_start = u32::MAX;
    let mut cur_ref_end = 0u32;

    for it in items {
        let starts_new = cur_ref_start != u32::MAX && it.reach_left > cur_ref_end;
        if starts_new {
            islands.push(IslandSpan {
                base_range: (cur_b_start, cur_b_end),
                call_range: (cur_c_start, cur_c_end),
                ref_start: cur_ref_start,
                ref_end: cur_ref_end.min(contig_len),
            });
            cur_b_start = cur_b_end;
            cur_c_start = cur_c_end;
            cur_ref_start = it.reach_left;
            cur_ref_end = it.reach_right;
        } else {
            cur_ref_start = cur_ref_start.min(it.reach_left);
            cur_ref_end = cur_ref_end.max(it.reach_right);
        }
        if it.is_base {
            cur_b_end = it.idx + 1;
        } else {
            cur_c_end = it.idx + 1;
        }
    }
    if cur_ref_start != u32::MAX {
        let _ = cur_ref_start.min(items_first_start(base, calls));
        islands.push(IslandSpan {
            base_range: (cur_b_start, cur_b_end),
            call_range: (cur_c_start, cur_c_end),
            ref_start: cur_ref_start.min(contig_len),
            ref_end: cur_ref_end.min(contig_len),
        });
    }
    islands
}

#[inline]
fn items_first_start(base: &[EvalVariant], calls: &[EvalVariant]) -> u32 {
    match (base.first(), calls.first()) {
        (Some(b), Some(c)) => b.min_start().min(c.min_start()),
        (Some(b), None) => b.min_start(),
        (None, Some(c)) => c.min_start(),
        (None, None) => 0,
    }
}

/// Compact FIFO queue backed by `Vec<u8>` + head offset so common-prefix popping is O(1) and
/// empty queues allocate zero heap memory.
#[derive(Clone, Default, PartialEq, Eq, Hash)]
struct PendingBuf {
    data: Vec<u8>,
    head: usize,
}

impl PendingBuf {
    #[inline]
    fn is_empty(&self) -> bool {
        self.head >= self.data.len()
    }

    #[inline]
    fn slice(&self) -> &[u8] {
        &self.data[self.head..]
    }

    #[inline]
    fn consume(&mut self, n: usize) {
        self.head += n;
        if self.head >= self.data.len() {
            self.head = 0;
            self.data.clear();
        }
    }

    #[inline]
    fn push_bytes(&mut self, bytes: &[u8]) {
        if bytes.is_empty() {
            return;
        }
        if self.head == self.data.len() {
            self.head = 0;
            self.data.clear();
        } else if self.head > 64 && self.head * 2 >= self.data.len() {
            self.data.copy_within(self.head.., 0);
            self.data.truncate(self.data.len() - self.head);
            self.head = 0;
        }
        self.data.extend_from_slice(bytes);
    }
}

/// Full replay state for one path in Cleary et al. best-first search.
#[derive(Clone, PartialEq, Eq)]
struct ReplayState {
    b_idx: u16,
    c_idx: u16,
    b_pos: [u32; 2],
    c_pos: [u32; 2],
    b_buf: [PendingBuf; 2],
    c_buf: [PendingBuf; 2],
    tp_base: u16,
    tp_call: u16,
    excl_base: u16,
    excl_call: u16,
    // Maximum raw REF end (`pos0 + ref_len`) accepted so far on each side; enforced when `!ref_overlap`
    // to match RTG Tools 3.13 default non-overlap semantics.
    b_max_ref_end: u32,
    c_max_ref_end: u32,
    // Sorted `(ps_key, polarity)` entries locked in this path when `--phase-strict` is enabled.
    // `ps_key` has bit 31 clear for baseline phase sets and set for call phase sets.
    ps_polarity: Vec<(u32, u8)>,
    // Parent index + variant index chosen when advancing that parent's decision, for reconstruction.
    hist_id: u32,
}

#[inline]
fn lookup_ps_polarity(ps_map: &[(u32, u8)], ps_key: u32) -> Option<u8> {
    ps_map
        .binary_search_by_key(&ps_key, |&(k, _)| k)
        .ok()
        .map(|i| ps_map[i].1)
}

#[inline]
fn lock_ps_polarity(ps_map: &mut Vec<(u32, u8)>, ps_key: u32, pol: u8) {
    match ps_map.binary_search_by_key(&ps_key, |&(k, _)| k) {
        Ok(i) => ps_map[i].1 = pol,
        Err(i) => ps_map.insert(i, (ps_key, pol)),
    }
}

impl ReplayState {
    /// Smaller penalty (total excluded), then larger matched baseline/call count.
    #[inline]
    fn rank_key(&self) -> (u32, std::cmp::Reverse<u16>, std::cmp::Reverse<u16>, std::cmp::Reverse<u32>) {
        let penalty = u32::from(self.excl_base) + u32::from(self.excl_call);
        (
            penalty,
            std::cmp::Reverse(self.tp_base),
            std::cmp::Reverse(self.tp_call),
            std::cmp::Reverse(u32::from(self.b_idx) + u32::from(self.c_idx)),
        )
    }
}

impl Ord for ReplayState {
    fn cmp(&self, other: &Self) -> Ordering {
        // BinaryHeap is a max-heap: reverse `rank_key` so smallest penalty / largest TP pops first.
        other.rank_key().cmp(&self.rank_key())
    }
}

impl PartialOrd for ReplayState {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Clone, Copy)]
struct HistNode {
    parent: u32,
    is_base: bool,
    local_idx: u16,
    matched: bool,
}

/// Outcome of replaying a single island at a fixed threshold.
#[derive(Clone, Debug)]
pub struct ReplayOutcome {
    pub base_matched: Vec<bool>,
    pub call_matched: Vec<bool>,
    pub too_complex: bool,
    pub max_complexity: usize,
}

#[inline]
fn next_start(vars: &[EvalVariant], active: &[usize], idx: usize, island_end: u32) -> u32 {
    active
        .get(idx)
        .map_or(island_end, |&vi| vars[vi].min_start())
}

/// Normalize buffers and fast-forward reference coordinates along both haplotypes (`h=0, 1`),
/// pruning immediately on any sequence mismatch.
#[allow(clippy::too_many_arguments)]
fn normalize_state(
    st: &mut ReplayState,
    base: &[EvalVariant],
    b_act: &[usize],
    calls: &[EvalVariant],
    c_act: &[usize],
    ref_seq: &[u8],
    island_end: u32,
    squash_ploidy: bool,
) -> bool {
    let hap_count = if squash_ploidy { 1 } else { 2 };
    let b_next = next_start(base, b_act, usize::from(st.b_idx), island_end);
    let c_next = next_start(calls, c_act, usize::from(st.c_idx), island_end);

    for h in 0..hap_count {
        loop {
            let mut progressed = false;
            // 1. Compare buffered bytes directly against each other.
            if !st.b_buf[h].is_empty() && !st.c_buf[h].is_empty() {
                let bs = st.b_buf[h].slice();
                let cs = st.c_buf[h].slice();
                let n = bs.len().min(cs.len());
                if bs[..n] != cs[..n] {
                    return false;
                }
                st.b_buf[h].consume(n);
                st.c_buf[h].consume(n);
                progressed = true;
            }
            // 2. Compare single remaining buffer against reference up to the other side's next variant.
            if st.b_buf[h].is_empty() && !st.c_buf[h].is_empty() {
                let lim = b_next.min(island_end);
                let avail = lim.saturating_sub(st.b_pos[h]) as usize;
                let n = avail.min(st.c_buf[h].slice().len());
                if n > 0 {
                    let bpos = st.b_pos[h] as usize;
                    if ref_seq[bpos..bpos + n] != st.c_buf[h].slice()[..n] {
                        return false;
                    }
                    st.b_pos[h] += n as u32;
                    st.c_buf[h].consume(n);
                    progressed = true;
                }
            }
            if st.c_buf[h].is_empty() && !st.b_buf[h].is_empty() {
                let lim = c_next.min(island_end);
                let avail = lim.saturating_sub(st.c_pos[h]) as usize;
                let n = avail.min(st.b_buf[h].slice().len());
                if n > 0 {
                    let cpos = st.c_pos[h] as usize;
                    if ref_seq[cpos..cpos + n] != st.b_buf[h].slice()[..n] {
                        return false;
                    }
                    st.c_pos[h] += n as u32;
                    st.b_buf[h].consume(n);
                    progressed = true;
                }
            }
            // 3. When both buffers are empty, fast-forward both positions in lockstep up to earliest variant.
            if st.b_buf[h].is_empty() && st.c_buf[h].is_empty() {
                let b_avail = b_next.min(island_end).saturating_sub(st.b_pos[h]);
                let c_avail = c_next.min(island_end).saturating_sub(st.c_pos[h]);
                let n = b_avail.min(c_avail) as usize;
                if n > 0 {
                    let bp = st.b_pos[h] as usize;
                    let cp = st.c_pos[h] as usize;
                    if bp != cp && ref_seq[bp..bp + n] != ref_seq[cp..cp + n] {
                        return false;
                    }
                    st.b_pos[h] += n as u32;
                    st.c_pos[h] += n as u32;
                    progressed = true;
                }
            }
            if !progressed {
                break;
            }
        }
    }
    true
}

/// Apply `allele` onto haplotype `h` of one side (`is_base = true` -> baseline, else call).
/// Returns `false` if this variant overlaps an already-placed variant on haplotype `h`.
#[inline]
fn apply_allele_on_hap(
    pos: &mut u32,
    buf: &mut PendingBuf,
    allele: &TrimmedAllele,
    ref_seq: &[u8],
) -> bool {
    if *pos > allele.start {
        return false;
    }
    if *pos < allele.start {
        buf.push_bytes(&ref_seq[*pos as usize..allele.start as usize]);
    }
    buf.push_bytes(allele.seq.as_slice());
    *pos = allele.end;
    true
}

/// Replay selected subsets `b_act` and `c_act` over `[island.ref_start, island.ref_end)`.
#[allow(clippy::too_many_arguments)]
pub fn replay_subset(
    base: &[EvalVariant],
    b_act: &[usize],
    calls: &[EvalVariant],
    c_act: &[usize],
    ref_seq: &[u8],
    ref_start: u32,
    ref_end: u32,
    squash_ploidy: bool,
    phase_strict: bool,
    ref_overlap: bool,
    max_paths: usize,
) -> ReplayOutcome {
    let mut base_matched = vec![false; base.len()];
    let mut call_matched = vec![false; calls.len()];

    if b_act.is_empty() && c_act.is_empty() {
        return ReplayOutcome {
            base_matched,
            call_matched,
            too_complex: false,
            max_complexity: 1,
        };
    }
    if b_act.is_empty() || c_act.is_empty() {
        return ReplayOutcome {
            base_matched,
            call_matched,
            too_complex: false,
            max_complexity: 1,
        };
    }
    // O(1) exact 1-vs-1 fast path.
    if b_act.len() == 1 && c_act.len() == 1 {
        let bi = b_act[0];
        let ci = c_act[0];
        if base[bi].exact_diploid_eq(&calls[ci], squash_ploidy) {
            base_matched[bi] = true;
            call_matched[ci] = true;
            return ReplayOutcome {
                base_matched,
                call_matched,
                too_complex: false,
                max_complexity: 1,
            };
        }
    }

    let hap_count = if squash_ploidy { 1 } else { 2 };
    let mut init = ReplayState {
        b_idx: 0,
        c_idx: 0,
        b_pos: [ref_start; 2],
        c_pos: [ref_start; 2],
        b_buf: [PendingBuf::default(), PendingBuf::default()],
        c_buf: [PendingBuf::default(), PendingBuf::default()],
        tp_base: 0,
        tp_call: 0,
        excl_base: 0,
        excl_call: 0,
        b_max_ref_end: 0,
        c_max_ref_end: 0,
        ps_polarity: Vec::new(),
        hist_id: 0,
    };
    if !normalize_state(
        &mut init,
        base,
        b_act,
        calls,
        c_act,
        ref_seq,
        ref_end,
        squash_ploidy,
    ) {
        return ReplayOutcome {
            base_matched,
            call_matched,
            too_complex: false,
            max_complexity: 1,
        };
    }

    let mut hist: Vec<HistNode> = Vec::with_capacity(64);
    hist.push(HistNode {
        parent: u32::MAX,
        is_base: true,
        local_idx: 0,
        matched: false,
    });

    let mut heap: BinaryHeap<ReplayState> = BinaryHeap::with_capacity(64);
    heap.push(init);

    // Sync-point and general full-state deduplication: keeps best score for identical replay state.
    #[derive(Hash, PartialEq, Eq)]
    struct SeenKey {
        b_idx: u16,
        c_idx: u16,
        b_pos: [u32; 2],
        c_pos: [u32; 2],
        b_buf: [Vec<u8>; 2],
        c_buf: [Vec<u8>; 2],
        b_max_ref_end: u32,
        c_max_ref_end: u32,
        ps_polarity: Vec<(u32, u8)>,
    }
    let mut seen: HashMap<SeenKey, (u16, u16, u16)> = HashMap::with_capacity(64);
    let mut max_complexity = 1usize;
    let mut iterations = 0usize;

    let push_child = |heap: &mut BinaryHeap<ReplayState>,
                      hist: &mut Vec<HistNode>,
                      seen: &mut HashMap<SeenKey, (u16, u16, u16)>,
                      mut child: ReplayState,
                      is_base: bool,
                      local_idx: u16,
                      matched: bool| {
        if !normalize_state(
            &mut child,
            base,
            b_act,
            calls,
            c_act,
            ref_seq,
            ref_end,
            squash_ploidy,
        ) {
            return;
        }
        let penalty = child.excl_base + child.excl_call;
        let key = SeenKey {
            b_idx: child.b_idx,
            c_idx: child.c_idx,
            b_pos: child.b_pos,
            c_pos: child.c_pos,
            b_buf: [
                child.b_buf[0].slice().to_vec(),
                child.b_buf[1].slice().to_vec(),
            ],
            c_buf: [
                child.c_buf[0].slice().to_vec(),
                child.c_buf[1].slice().to_vec(),
            ],
            b_max_ref_end: if ref_overlap { 0 } else { child.b_max_ref_end },
            c_max_ref_end: if ref_overlap { 0 } else { child.c_max_ref_end },
            ps_polarity: if phase_strict {
                child.ps_polarity.clone()
            } else {
                Vec::new()
            },
        };
        if let Some(&(best_pen, best_tpb, best_tpc)) = seen.get(&key) {
            if penalty > best_pen
                || (penalty == best_pen
                    && (child.tp_base < best_tpb
                        || (child.tp_base == best_tpb && child.tp_call <= best_tpc)))
            {
                return;
            }
        }
        seen.insert(key, (penalty, child.tp_base, child.tp_call));
        let nid = hist.len() as u32;
        hist.push(HistNode {
            parent: child.hist_id,
            is_base,
            local_idx,
            matched,
        });
        child.hist_id = nid;
        heap.push(child);
    };

    while let Some(st) = heap.pop() {
        max_complexity = max_complexity.max(heap.len() + 1);
        iterations += 1;
        if heap.len() > max_paths || iterations > max_paths * 4 {
            return ReplayOutcome {
                base_matched,
                call_matched,
                too_complex: true,
                max_complexity,
            };
        }

        let b_done = usize::from(st.b_idx) == b_act.len();
        let c_done = usize::from(st.c_idx) == c_act.len();
        if b_done && c_done {
            let ok = (0..hap_count).all(|h| {
                st.b_buf[h].is_empty()
                    && st.c_buf[h].is_empty()
                    && st.b_pos[h] == ref_end
                    && st.c_pos[h] == ref_end
            });
            if ok {
                let mut cur = st.hist_id;
                while cur != 0 && cur != u32::MAX {
                    let hn = hist[cur as usize];
                    if hn.matched {
                        if hn.is_base {
                            base_matched[b_act[usize::from(hn.local_idx)]] = true;
                        } else {
                            call_matched[c_act[usize::from(hn.local_idx)]] = true;
                        }
                    }
                    cur = hn.parent;
                }
                return ReplayOutcome {
                    base_matched,
                    call_matched,
                    too_complex: false,
                    max_complexity,
                };
            }
            continue;
        }

        // Branch on whichever side is not finished and has the earlier next start (or is blocking an
        // opposing buffer that reached `pos == next_start`).
        let choose_base = if b_done {
            false
        } else if c_done {
            true
        } else {
            let bs = next_start(base, b_act, usize::from(st.b_idx), ref_end);
            let cs = next_start(calls, c_act, usize::from(st.c_idx), ref_end);
            let c_blocking = (0..hap_count)
                .any(|h| st.c_pos[h] == cs && !st.b_buf[h].is_empty() && st.c_buf[h].is_empty());
            let b_blocking = (0..hap_count)
                .any(|h| st.b_pos[h] == bs && !st.c_buf[h].is_empty() && st.b_buf[h].is_empty());
            if b_blocking != c_blocking {
                b_blocking
            } else {
                bs <= cs
            }
        };

        if choose_base {
            let li = st.b_idx;
            let v = &base[b_act[usize::from(li)]];
            // Option 0: Skip (exclude) this baseline variant.
            {
                let mut ch = st.clone();
                ch.b_idx = li + 1;
                ch.excl_base += 1;
                push_child(&mut heap, &mut hist, &mut seen, ch, true, li, false);
            }
            let can_accept = ref_overlap || v.prefix_trimmed_start >= st.b_max_ref_end;
            let next_max_end = st.b_max_ref_end.max(v.pos0.saturating_add(v.ref_len));
            if !can_accept {
                // RTG default prohibits overlapping raw REF spans on the same side.
            } else if squash_ploidy {
                let mut try_alt = |allele: &TrimmedAllele| {
                    let mut ch = st.clone();
                    if apply_allele_on_hap(&mut ch.b_pos[0], &mut ch.b_buf[0], allele, ref_seq) {
                        if !ref_overlap {
                            ch.b_max_ref_end = next_max_end;
                        }
                        ch.b_idx = li + 1;
                        ch.tp_base += 1;
                        push_child(&mut heap, &mut hist, &mut seen, ch, true, li, true);
                    }
                };
                match &v.gt {
                    Genotype::Het(a) | Genotype::HomAlt(a) => try_alt(a),
                    Genotype::Compound(a, b) => {
                        try_alt(a);
                        try_alt(b);
                    }
                }
            } else {
                let sym = st.b_pos[0] == st.b_pos[1]
                    && st.c_pos[0] == st.c_pos[1]
                    && st.b_buf[0].slice() == st.b_buf[1].slice()
                    && st.c_buf[0].slice() == st.c_buf[1].slice()
                    && !(phase_strict && v.phased && v.phase_set.is_some());
                let ps_key = if phase_strict && v.phased {
                    v.phase_set.map(|ps| ps & 0x7FFF_FFFF)
                } else {
                    None
                };
                let locked_pol = ps_key.and_then(|pk| lookup_ps_polarity(&st.ps_polarity, pk));
                match &v.gt {
                    Genotype::Het(a) => {
                        let try_hap = |hap: usize, pol_to_lock: Option<u8>, heap: &mut BinaryHeap<ReplayState>, hist: &mut Vec<HistNode>, seen: &mut HashMap<SeenKey, (u16, u16, u16)>| {
                            let mut ch = st.clone();
                            if apply_allele_on_hap(&mut ch.b_pos[hap], &mut ch.b_buf[hap], a, ref_seq) {
                                if !ref_overlap {
                                    ch.b_max_ref_end = next_max_end;
                                }
                                if let (Some(pk), Some(pol)) = (ps_key, pol_to_lock) {
                                    lock_ps_polarity(&mut ch.ps_polarity, pk, pol);
                                }
                                ch.b_idx = li + 1;
                                ch.tp_base += 1;
                                push_child(heap, hist, seen, ch, true, li, true);
                            }
                        };
                        if let Some(pol) = locked_pol {
                            let hap = usize::from((v.het_hap ^ pol) & 1);
                            try_hap(hap, None, &mut heap, &mut hist, &mut seen);
                        } else if ps_key.is_some() {
                            let h_norm = usize::from(v.het_hap & 1);
                            let h_flip = h_norm ^ 1;
                            try_hap(h_norm, Some(0), &mut heap, &mut hist, &mut seen);
                            try_hap(h_flip, Some(1), &mut heap, &mut hist, &mut seen);
                        } else {
                            try_hap(0, None, &mut heap, &mut hist, &mut seen);
                            if !sym {
                                try_hap(1, None, &mut heap, &mut hist, &mut seen);
                            }
                        }
                    }
                    Genotype::HomAlt(a) => {
                        let mut ch = st.clone();
                        if apply_allele_on_hap(&mut ch.b_pos[0], &mut ch.b_buf[0], a, ref_seq)
                            && apply_allele_on_hap(&mut ch.b_pos[1], &mut ch.b_buf[1], a, ref_seq)
                        {
                            if !ref_overlap {
                                ch.b_max_ref_end = next_max_end;
                            }
                            ch.b_idx = li + 1;
                            ch.tp_base += 1;
                            push_child(&mut heap, &mut hist, &mut seen, ch, true, li, true);
                        }
                    }
                    Genotype::Compound(a, b) => {
                        let try_ord = |h0: &TrimmedAllele, h1: &TrimmedAllele, pol_to_lock: Option<u8>, heap: &mut BinaryHeap<ReplayState>, hist: &mut Vec<HistNode>, seen: &mut HashMap<SeenKey, (u16, u16, u16)>| {
                            let mut ch = st.clone();
                            if apply_allele_on_hap(&mut ch.b_pos[0], &mut ch.b_buf[0], h0, ref_seq)
                                && apply_allele_on_hap(&mut ch.b_pos[1], &mut ch.b_buf[1], h1, ref_seq)
                            {
                                if !ref_overlap {
                                    ch.b_max_ref_end = next_max_end;
                                }
                                if let (Some(pk), Some(pol)) = (ps_key, pol_to_lock) {
                                    lock_ps_polarity(&mut ch.ps_polarity, pk, pol);
                                }
                                ch.b_idx = li + 1;
                                ch.tp_base += 1;
                                push_child(heap, hist, seen, ch, true, li, true);
                            }
                        };
                        if let Some(pol) = locked_pol {
                            if pol == 0 {
                                try_ord(a, b, None, &mut heap, &mut hist, &mut seen);
                            } else {
                                try_ord(b, a, None, &mut heap, &mut hist, &mut seen);
                            }
                        } else if ps_key.is_some() {
                            try_ord(a, b, Some(0), &mut heap, &mut hist, &mut seen);
                            try_ord(b, a, Some(1), &mut heap, &mut hist, &mut seen);
                        } else {
                            try_ord(a, b, None, &mut heap, &mut hist, &mut seen);
                            if !sym {
                                try_ord(b, a, None, &mut heap, &mut hist, &mut seen);
                            }
                        }
                    }
                }
            }
        } else {
            let li = st.c_idx;
            let v = &calls[c_act[usize::from(li)]];
            // Option 0: Skip (exclude) this call variant.
            {
                let mut ch = st.clone();
                ch.c_idx = li + 1;
                ch.excl_call += 1;
                push_child(&mut heap, &mut hist, &mut seen, ch, false, li, false);
            }
            let can_accept = ref_overlap || v.prefix_trimmed_start >= st.c_max_ref_end;
            let next_max_end = st.c_max_ref_end.max(v.pos0.saturating_add(v.ref_len));
            if !can_accept {
                // RTG default prohibits overlapping raw REF spans on the same side.
            } else if squash_ploidy {
                let mut try_alt = |allele: &TrimmedAllele| {
                    let mut ch = st.clone();
                    if apply_allele_on_hap(&mut ch.c_pos[0], &mut ch.c_buf[0], allele, ref_seq) {
                        if !ref_overlap {
                            ch.c_max_ref_end = next_max_end;
                        }
                        ch.c_idx = li + 1;
                        ch.tp_call += 1;
                        push_child(&mut heap, &mut hist, &mut seen, ch, false, li, true);
                    }
                };
                match &v.gt {
                    Genotype::Het(a) | Genotype::HomAlt(a) => try_alt(a),
                    Genotype::Compound(a, b) => {
                        try_alt(a);
                        try_alt(b);
                    }
                }
            } else {
                let sym = st.b_pos[0] == st.b_pos[1]
                    && st.c_pos[0] == st.c_pos[1]
                    && st.b_buf[0].slice() == st.b_buf[1].slice()
                    && st.c_buf[0].slice() == st.c_buf[1].slice()
                    && !(phase_strict && v.phased && v.phase_set.is_some());
                let ps_key = if phase_strict && v.phased {
                    v.phase_set.map(|ps| 0x8000_0000 | (ps & 0x7FFF_FFFF))
                } else {
                    None
                };
                let locked_pol = ps_key.and_then(|pk| lookup_ps_polarity(&st.ps_polarity, pk));
                match &v.gt {
                    Genotype::Het(a) => {
                        let try_hap = |hap: usize, pol_to_lock: Option<u8>, heap: &mut BinaryHeap<ReplayState>, hist: &mut Vec<HistNode>, seen: &mut HashMap<SeenKey, (u16, u16, u16)>| {
                            let mut ch = st.clone();
                            if apply_allele_on_hap(&mut ch.c_pos[hap], &mut ch.c_buf[hap], a, ref_seq) {
                                if !ref_overlap {
                                    ch.c_max_ref_end = next_max_end;
                                }
                                if let (Some(pk), Some(pol)) = (ps_key, pol_to_lock) {
                                    lock_ps_polarity(&mut ch.ps_polarity, pk, pol);
                                }
                                ch.c_idx = li + 1;
                                ch.tp_call += 1;
                                push_child(heap, hist, seen, ch, false, li, true);
                            }
                        };
                        if let Some(pol) = locked_pol {
                            let hap = usize::from((v.het_hap ^ pol) & 1);
                            try_hap(hap, None, &mut heap, &mut hist, &mut seen);
                        } else if ps_key.is_some() {
                            let h_norm = usize::from(v.het_hap & 1);
                            let h_flip = h_norm ^ 1;
                            try_hap(h_norm, Some(0), &mut heap, &mut hist, &mut seen);
                            try_hap(h_flip, Some(1), &mut heap, &mut hist, &mut seen);
                        } else {
                            try_hap(0, None, &mut heap, &mut hist, &mut seen);
                            if !sym {
                                try_hap(1, None, &mut heap, &mut hist, &mut seen);
                            }
                        }
                    }
                    Genotype::HomAlt(a) => {
                        let mut ch = st.clone();
                        if apply_allele_on_hap(&mut ch.c_pos[0], &mut ch.c_buf[0], a, ref_seq)
                            && apply_allele_on_hap(&mut ch.c_pos[1], &mut ch.c_buf[1], a, ref_seq)
                        {
                            if !ref_overlap {
                                ch.c_max_ref_end = next_max_end;
                            }
                            ch.c_idx = li + 1;
                            ch.tp_call += 1;
                            push_child(&mut heap, &mut hist, &mut seen, ch, false, li, true);
                        }
                    }
                    Genotype::Compound(a, b) => {
                        let try_ord = |h0: &TrimmedAllele, h1: &TrimmedAllele, pol_to_lock: Option<u8>, heap: &mut BinaryHeap<ReplayState>, hist: &mut Vec<HistNode>, seen: &mut HashMap<SeenKey, (u16, u16, u16)>| {
                            let mut ch = st.clone();
                            if apply_allele_on_hap(&mut ch.c_pos[0], &mut ch.c_buf[0], h0, ref_seq)
                                && apply_allele_on_hap(&mut ch.c_pos[1], &mut ch.c_buf[1], h1, ref_seq)
                            {
                                if !ref_overlap {
                                    ch.c_max_ref_end = next_max_end;
                                }
                                if let (Some(pk), Some(pol)) = (ps_key, pol_to_lock) {
                                    lock_ps_polarity(&mut ch.ps_polarity, pk, pol);
                                }
                                ch.c_idx = li + 1;
                                ch.tp_call += 1;
                                push_child(heap, hist, seen, ch, false, li, true);
                            }
                        };
                        if let Some(pol) = locked_pol {
                            if pol == 0 {
                                try_ord(a, b, None, &mut heap, &mut hist, &mut seen);
                            } else {
                                try_ord(b, a, None, &mut heap, &mut hist, &mut seen);
                            }
                        } else if ps_key.is_some() {
                            try_ord(a, b, Some(0), &mut heap, &mut hist, &mut seen);
                            try_ord(b, a, Some(1), &mut heap, &mut hist, &mut seen);
                        } else {
                            try_ord(a, b, None, &mut heap, &mut hist, &mut seen);
                            if !sym {
                                try_ord(b, a, None, &mut heap, &mut hist, &mut seen);
                            }
                        }
                    }
                }
            }
        }
    }

    ReplayOutcome {
        base_matched,
        call_matched,
        too_complex: false,
        max_complexity,
    }
}

/// Incremental ROC event contributed at descending score threshold `score` (where `f64::NEG_INFINITY`
/// represents unscored calls active only at `None` / lowest threshold).
#[derive(Clone, Copy, Debug)]
pub struct RocDelta {
    pub score: f64,
    pub d_tp_base_all: f64,
    pub d_tp_call_all: f64,
    pub d_fp_all: f64,
    pub d_tp_base_snp_raw: f64,
    pub d_tp_call_snp: f64,
    pub d_fp_snp: f64,
    pub d_tp_base_indel_raw: f64,
    pub d_tp_call_indel: f64,
    pub d_fp_indel: f64,
}

/// Full per-island evaluation output (including both thresholded ROC deltas and lowest-threshold
/// final TP/FP/FN variant assignments).
#[derive(Clone, Debug)]
pub struct IslandEvalResult {
    pub base_matched_ids: Vec<u32>,
    pub base_fn_ids: Vec<u32>,
    pub call_tp_ids: Vec<u32>,
    pub call_fp_ids: Vec<u32>,
    pub excluded_base_ids: Vec<u32>,
    pub roc_deltas: Vec<RocDelta>,
    pub too_complex_region: Option<(u32, u32)>,
    pub max_complexity: usize,
}

/// Aggregated per-threshold ROC counters allowing parallel reduction without storing millions
/// of individual [`RocDelta`] records.
#[derive(Clone, Copy, Debug, Default)]
pub struct RocAccum {
    pub tp_base_all: f64,
    pub tp_call_all: f64,
    pub fp_all: f64,
    pub tp_base_snp_raw: f64,
    pub tp_call_snp: f64,
    pub fp_snp: f64,
    pub tp_base_indel_raw: f64,
    pub tp_call_indel: f64,
    pub fp_indel: f64,
}

impl RocAccum {
    #[inline]
    pub fn add_delta(&mut self, d: &RocDelta) {
        self.tp_base_all += d.d_tp_base_all;
        self.tp_call_all += d.d_tp_call_all;
        self.fp_all += d.d_fp_all;
        self.tp_base_snp_raw += d.d_tp_base_snp_raw;
        self.tp_call_snp += d.d_tp_call_snp;
        self.fp_snp += d.d_fp_snp;
        self.tp_base_indel_raw += d.d_tp_base_indel_raw;
        self.tp_call_indel += d.d_tp_call_indel;
        self.fp_indel += d.d_fp_indel;
    }

    #[inline]
    pub fn merge(&mut self, o: &Self) {
        self.tp_base_all += o.tp_base_all;
        self.tp_call_all += o.tp_call_all;
        self.fp_all += o.fp_all;
        self.tp_base_snp_raw += o.tp_base_snp_raw;
        self.tp_call_snp += o.tp_call_snp;
        self.fp_snp += o.fp_snp;
        self.tp_base_indel_raw += o.tp_base_indel_raw;
        self.tp_call_indel += o.tp_call_indel;
        self.fp_indel += o.fp_indel;
    }
}

type IslandTotals = RocAccum;

fn summarize_outcome(
    base: &[EvalVariant],
    calls: &[EvalVariant],
    c_act: &[usize],
    out: &ReplayOutcome,
) -> IslandTotals {
    let mut t = IslandTotals::default();
    let mut tp_b_eval = 0usize;
    for (bi, bv) in base.iter().enumerate() {
        if out.base_matched[bi] && bv.in_eval_region {
            tp_b_eval += 1;
        }
    }
    let mut tp_c_eval = 0usize;
    let mut tp_c_snp = 0usize;
    let mut tp_c_indel = 0usize;
    for &ci in c_act {
        let cv = &calls[ci];
        if !cv.in_eval_region {
            continue;
        }
        if out.call_matched[ci] {
            tp_c_eval += 1;
            if !cv.roc_star_excluded {
                match cv.kind {
                    VarKind::Snp => tp_c_snp += 1,
                    VarKind::Indel => tp_c_indel += 1,
                    VarKind::Mnp => {}
                }
            }
        } else {
            t.fp_all += 1.0;
            if !cv.roc_star_excluded {
                match cv.kind {
                    VarKind::Snp => t.fp_snp += 1.0,
                    VarKind::Indel => t.fp_indel += 1.0,
                    VarKind::Mnp => {}
                }
            }
        }
    }
    t.tp_base_all = tp_b_eval as f64;
    t.tp_call_all = tp_c_eval as f64;
    t.tp_call_snp = tp_c_snp as f64;
    t.tp_call_indel = tp_c_indel as f64;
    if tp_c_eval > 0 && tp_b_eval > 0 {
        let w = tp_b_eval as f64 / tp_c_eval as f64;
        t.tp_base_snp_raw = w * (tp_c_snp as f64);
        t.tp_base_indel_raw = w * (tp_c_indel as f64);
    }
    t
}

/// Evaluate one coarse island across all distinct call scores present in it (producing exact global
/// thresholded ROC curves and final `@all-calls` TP/FP/FN sets).
#[allow(clippy::too_many_arguments)]
pub fn evaluate_island(
    base: &[EvalVariant],
    calls: &[EvalVariant],
    ref_seq: &[u8],
    ref_start: u32,
    ref_end: u32,
    squash_ploidy: bool,
    phase_strict: bool,
    ref_overlap: bool,
    max_paths: usize,
) -> IslandEvalResult {
    let b_all: Vec<usize> = (0..base.len()).collect();
    let c_all: Vec<usize> = (0..calls.len()).collect();

    // First evaluate with ALL calls active (determines final TP/FP/FN sets and TooComplex status).
    let full_out = replay_subset(
        base,
        &b_all,
        calls,
        &c_all,
        ref_seq,
        ref_start,
        ref_end,
        squash_ploidy,
        phase_strict,
        ref_overlap,
        max_paths,
    );
    if full_out.too_complex {
        return IslandEvalResult {
            base_matched_ids: Vec::new(),
            base_fn_ids: Vec::new(),
            call_tp_ids: Vec::new(),
            call_fp_ids: Vec::new(),
            excluded_base_ids: base.iter().filter(|v| v.in_eval_region).map(|v| v.record_id).collect(),
            roc_deltas: Vec::new(),
            too_complex_region: Some((ref_start, ref_end)),
            max_complexity: full_out.max_complexity,
        };
    }

    let mut base_matched_ids = Vec::new();
    let mut base_fn_ids = Vec::new();
    for (bi, bv) in base.iter().enumerate() {
        if !bv.in_eval_region {
            continue;
        }
        if full_out.base_matched[bi] {
            base_matched_ids.push(bv.record_id);
        } else {
            base_fn_ids.push(bv.record_id);
        }
    }
    let mut call_tp_ids = Vec::new();
    let mut call_fp_ids = Vec::new();
    for (ci, cv) in calls.iter().enumerate() {
        if !cv.in_eval_region {
            continue;
        }
        if full_out.call_matched[ci] {
            call_tp_ids.push(cv.record_id);
        } else {
            call_fp_ids.push(cv.record_id);
        }
    }

    // Fast ROC construction:
    // Collect distinct sorted scores (descending) of `in_eval_region` calls.
    let mut scores: Vec<f64> = calls
        .iter()
        .filter(|c| c.in_eval_region)
        .map(|c| c.score.unwrap_or(f64::NEG_INFINITY))
        .collect();
    scores.sort_by(|a, b| b.total_cmp(a));
    scores.dedup_by(|a, b| a.total_cmp(b) == Ordering::Equal);

    let mut roc_deltas = Vec::with_capacity(scores.len());
    if scores.is_empty() {
        // Nothing scored in eval region.
    } else if scores.len() == 1 || base.is_empty() {
        // All calls share a single score OR there are zero baseline variants (pure FP).
        let full_tot = summarize_outcome(base, calls, &c_all, &full_out);
        if base.is_empty() {
            for &ci in &c_all {
                let cv = &calls[ci];
                if !cv.in_eval_region {
                    continue;
                }
                let sc = cv.score.unwrap_or(f64::NEG_INFINITY);
                roc_deltas.push(RocDelta {
                    score: sc,
                    d_tp_base_all: 0.0,
                    d_tp_call_all: 0.0,
                    d_fp_all: 1.0,
                    d_tp_base_snp_raw: 0.0,
                    d_tp_call_snp: 0.0,
                    d_fp_snp: if !cv.roc_star_excluded && cv.kind == VarKind::Snp { 1.0 } else { 0.0 },
                    d_tp_base_indel_raw: 0.0,
                    d_tp_call_indel: 0.0,
                    d_fp_indel: if !cv.roc_star_excluded && cv.kind == VarKind::Indel { 1.0 } else { 0.0 },
                });
            }
        } else {
            roc_deltas.push(RocDelta {
                score: scores[0],
                d_tp_base_all: full_tot.tp_base_all,
                d_tp_call_all: full_tot.tp_call_all,
                d_fp_all: full_tot.fp_all,
                d_tp_base_snp_raw: full_tot.tp_base_snp_raw,
                d_tp_call_snp: full_tot.tp_call_snp,
                d_fp_snp: full_tot.fp_snp,
                d_tp_base_indel_raw: full_tot.tp_base_indel_raw,
                d_tp_call_indel: full_tot.tp_call_indel,
                d_fp_indel: full_tot.fp_indel,
            });
        }
    } else {
        // Multi-threshold island with >= 2 distinct call scores and >= 1 baseline variant:
        // replay per distinct descending score threshold inside the island so global ROC curves
        // remain exact even when high-score vs low-score calls interact.
        let mut prev = IslandTotals::default();
        let last_idx = scores.len() - 1;
        for (si, &thr) in scores.iter().enumerate() {
            let cur_tot = if si == last_idx {
                summarize_outcome(base, calls, &c_all, &full_out)
            } else {
                // Keep all non-eval-region flanking calls plus eval-region calls with score >= thr.
                let c_sub: Vec<usize> = c_all
                    .iter()
                    .copied()
                    .filter(|&ci| {
                        let cv = &calls[ci];
                        !cv.in_eval_region || cv.score.unwrap_or(f64::NEG_INFINITY) >= thr
                    })
                    .collect();
                let sub_out = replay_subset(
                    base,
                    &b_all,
                    calls,
                    &c_sub,
                    ref_seq,
                    ref_start,
                    ref_end,
                    squash_ploidy,
                    phase_strict,
                    ref_overlap,
                    max_paths,
                );
                if sub_out.too_complex {
                    summarize_outcome(base, calls, &c_sub, &full_out)
                } else {
                    summarize_outcome(base, calls, &c_sub, &sub_out)
                }
            };
            roc_deltas.push(RocDelta {
                score: thr,
                d_tp_base_all: cur_tot.tp_base_all - prev.tp_base_all,
                d_tp_call_all: cur_tot.tp_call_all - prev.tp_call_all,
                d_fp_all: cur_tot.fp_all - prev.fp_all,
                d_tp_base_snp_raw: cur_tot.tp_base_snp_raw - prev.tp_base_snp_raw,
                d_tp_call_snp: cur_tot.tp_call_snp - prev.tp_call_snp,
                d_fp_snp: cur_tot.fp_snp - prev.fp_snp,
                d_tp_base_indel_raw: cur_tot.tp_base_indel_raw - prev.tp_base_indel_raw,
                d_tp_call_indel: cur_tot.tp_call_indel - prev.tp_call_indel,
                d_fp_indel: cur_tot.fp_indel - prev.fp_indel,
            });
            prev = cur_tot;
        }
    }

    IslandEvalResult {
        base_matched_ids,
        base_fn_ids,
        call_tp_ids,
        call_fp_ids,
        excluded_base_ids: Vec::new(),
        roc_deltas,
        too_complex_region: None,
        max_complexity: full_out.max_complexity,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_var(
        id: u32,
        pos0: u32,
        ref_b: &[u8],
        gt_kind: &str,
        alt1: &[u8],
        alt2: Option<&[u8]>,
        score: Option<f64>,
    ) -> EvalVariant {
        let a1 = trim_allele(pos0, ref_b, alt1);
        let gt = match gt_kind {
            "het" => Genotype::Het(a1),
            "hom" => Genotype::HomAlt(a1),
            "comp" => {
                let a2 = trim_allele(pos0, ref_b, alt2.expect("alt2"));
                Genotype::Compound(a1, a2)
            }
            _ => panic!("bad gt_kind"),
        };
        let kind = classify_genotype(&gt);
        let mut pfx = ref_b.len().min(alt1.len());
        for i in 0..pfx {
            if ref_b[i] != alt1[i] {
                pfx = i;
                break;
            }
        }
        if let Some(a2) = alt2 {
            let lim = pfx.min(a2.len());
            pfx = lim;
            for i in 0..lim {
                if ref_b[i] != a2[i] {
                    pfx = i;
                    break;
                }
            }
        }
        EvalVariant {
            record_id: id,
            pos0,
            ref_len: ref_b.len() as u32,
            prefix_trimmed_start: pos0 + pfx as u32,
            gt,
            kind,
            score,
            in_eval_region: true,
            roc_star_excluded: false,
            phased: false,
            phase_set: None,
            het_hap: 0,
        }
    }

    fn eval_whole(base: Vec<EvalVariant>, calls: Vec<EvalVariant>, ref_seq: &[u8], squash: bool) -> IslandEvalResult {
        eval_whole_phased(base, calls, ref_seq, squash, false)
    }

    fn eval_whole_phased(
        base: Vec<EvalVariant>,
        calls: Vec<EvalVariant>,
        ref_seq: &[u8],
        squash: bool,
        phase_strict: bool,
    ) -> IslandEvalResult {
        eval_whole_opts(base, calls, ref_seq, squash, phase_strict, false)
    }

    fn eval_whole_opts(
        base: Vec<EvalVariant>,
        calls: Vec<EvalVariant>,
        ref_seq: &[u8],
        squash: bool,
        phase_strict: bool,
        ref_overlap: bool,
    ) -> IslandEvalResult {
        let islands = partition_islands(&base, &calls, ref_seq);
        assert_eq!(islands.len(), 1, "expected 1 island, got {}", islands.len());
        let isl = &islands[0];
        evaluate_island(
            &base[isl.base_range.0..isl.base_range.1],
            &calls[isl.call_range.0..isl.call_range.1],
            ref_seq,
            isl.ref_start,
            isl.ref_end,
            squash,
            phase_strict,
            ref_overlap,
            50_000,
        )
    }

    #[test]
    fn mnv_matches_two_adjacent_cis_snvs() {
        let ref_seq = b"GGGGACTTTT";
        let base = vec![mk_var(1, 4, b"AC", "het", b"GT", None, None)];
        let calls = vec![
            mk_var(10, 4, b"A", "het", b"G", None, Some(30.0)),
            mk_var(11, 5, b"C", "het", b"T", None, Some(30.0)),
        ];
        let res = eval_whole_opts(base, calls, ref_seq, false, false, true);
        assert_eq!(res.base_matched_ids, vec![1]);
        assert_eq!(res.call_tp_ids, vec![10, 11]);
        assert!(res.call_fp_ids.is_empty());
        assert!(res.base_fn_ids.is_empty());
    }

    #[test]
    fn shifted_tandem_repeat_deletion_matches() {
        // Homopolymer / dinucleotide repeat `ATATATATAT` from pos 4..14
        let ref_seq = b"GGGGATATATATATCCCC";
        // Baseline deletes AT at left end (pos 3: G->no, ref GAT -> G)
        let base = vec![mk_var(1, 3, b"GAT", "het", b"G", None, None)];
        // Call deletes AT at right end (pos 11: TAT -> T)
        let calls = vec![mk_var(2, 11, b"TAT", "het", b"T", None, Some(40.0))];
        let res = eval_whole_opts(base, calls, ref_seq, false, false, true);
        assert_eq!(res.base_matched_ids, vec![1]);
        assert_eq!(res.call_tp_ids, vec![2]);
    }

    #[test]
    fn shifted_homopolymer_insertion_matches() {
        let ref_seq = b"GGCCCCCCCCCCAA";
        // Insert CC at left edge vs right edge of homopolymer C10
        let base = vec![mk_var(1, 1, b"G", "hom", b"GCC", None, None)];
        let calls = vec![mk_var(2, 11, b"C", "hom", b"CCC", None, Some(45.0))];
        let res = eval_whole_opts(base, calls, ref_seq, false, false, true);
        assert_eq!(res.base_matched_ids, vec![1]);
        assert_eq!(res.call_tp_ids, vec![2]);
    }

    #[test]
    fn compound_het_matches_two_biallelic_hets_and_trans_snps() {
        let ref_seq = b"AAACGTAAA";
        // Compound 1/2 at pos 3: CGT -> A / T
        let base = vec![mk_var(1, 3, b"C", "comp", b"A", Some(b"T"), None)];
        let calls = vec![
            mk_var(10, 3, b"C", "het", b"A", None, Some(35.0)),
            mk_var(11, 3, b"C", "het", b"T", None, Some(25.0)),
        ];
        let res = eval_whole_opts(base, calls, ref_seq, false, false, true);
        assert_eq!(res.base_matched_ids, vec![1]);
        assert_eq!(res.call_tp_ids, vec![10, 11]);
    }

    #[test]
    fn trans_vs_hom_mismatch_under_diploid_matches_under_squash() {
        let ref_seq = b"AAAAACAAAA";
        let base = vec![mk_var(1, 5, b"C", "hom", b"T", None, None)];
        let calls = vec![mk_var(2, 5, b"C", "het", b"T", None, Some(30.0))];
        // Diploid: 1/1 != 0/1 -> FN + FP
        let res_dip = eval_whole(base.clone(), calls.clone(), ref_seq, false);
        assert!(res_dip.base_matched_ids.is_empty());
        assert_eq!(res_dip.base_fn_ids, vec![1]);
        assert_eq!(res_dip.call_fp_ids, vec![2]);
        // Squash ploidy: matches!
        let res_sq = eval_whole(base, calls, ref_seq, true);
        assert_eq!(res_sq.base_matched_ids, vec![1]);
        assert_eq!(res_sq.call_tp_ids, vec![2]);
    }

    #[test]
    fn complex_snv_plus_indel_matches_merged_haplotype() {
        let ref_seq = b"GGGGACGTCCCC";
        // Baseline: pos 4 A->T het + pos 6 G->GTT (ins TT) on SAME haplotype
        let base = vec![
            mk_var(1, 4, b"A", "het", b"T", None, None),
            mk_var(2, 6, b"G", "het", b"GTT", None, None),
        ];
        // Call represented as single complex allele pos 4 ACG -> TCGTT
        let calls = vec![mk_var(10, 4, b"ACG", "het", b"TCGTT", None, Some(50.0))];
        let res = eval_whole_opts(base, calls, ref_seq, false, false, true);
        assert_eq!(res.base_matched_ids, vec![1, 2]);
        assert_eq!(res.call_tp_ids, vec![10]);
    }

    #[test]
    fn flanking_out_of_eval_call_can_support_match_without_tp_fp_count() {
        let ref_seq = b"GGGGACGTCCCC";
        let b1 = mk_var(1, 4, b"AC", "het", b"GT", None, None);
        let c_in = mk_var(10, 4, b"A", "het", b"G", None, Some(40.0));
        let mut c_out = mk_var(11, 5, b"C", "het", b"T", None, Some(40.0));
        c_out.in_eval_region = false;
        let res = eval_whole(vec![b1], vec![c_in, c_out], ref_seq, false);
        assert_eq!(res.base_matched_ids, vec![1]);
        assert_eq!(res.call_tp_ids, vec![10]);
        assert!(res.call_fp_ids.is_empty());
    }

    #[test]
    fn complexity_cap_triggers_without_panicking() {
        let ref_seq = vec![b'A'; 128];
        let mut base = Vec::new();
        let mut calls = Vec::new();
        for i in 0..16u32 {
            // Identical het insertions in a polyA tract create exponential phase-equivalent combinations.
            base.push(mk_var(i, 10 + i * 2, b"A", "het", b"AA", None, None));
            calls.push(mk_var(100 + i, 11 + i * 2, b"A", "het", b"AA", None, Some(10.0)));
        }
        let res = evaluate_island(&base, &calls, &ref_seq, 8, 60, false, false, false, 4);
        assert!(res.too_complex_region.is_some());
        assert_eq!(res.excluded_base_ids.len(), 16);
    }

    #[test]
    fn default_mode_allows_het_phase_reassignment_for_mnv() {
        // Documents Review V8 semantics: default diploid replay matches adjacent het SNVs
        // against an MNV regardless of cis (0|1, 0|1) vs trans (0|1, 1|0) input phase labels.
        let ref_seq = b"GGGGCGCCCC";
        let base = vec![mk_var(1, 4, b"CG", "het", b"TA", None, None)];
        let calls_same_order = vec![
            mk_var(10, 4, b"C", "het", b"T", None, Some(50.0)),
            mk_var(11, 5, b"G", "het", b"A", None, Some(50.0)),
        ];
        let res = eval_whole(base, calls_same_order, ref_seq, false);
        assert_eq!(res.base_matched_ids, vec![1]);
        assert_eq!(res.call_tp_ids, vec![10, 11]);
        assert!(res.call_fp_ids.is_empty());
        assert!(res.base_fn_ids.is_empty());
    }

    #[test]
    fn phase_strict_distinguishes_cis_and_trans_ps_blocks() {
        let ref_seq = b"GGGGCGCCCC";
        let base = vec![mk_var(1, 4, b"CG", "het", b"TA", None, None)];

        let mut c1 = mk_var(10, 4, b"C", "het", b"T", None, Some(50.0));
        c1.phased = true;
        c1.phase_set = Some(10);
        c1.het_hap = 1; // 0|1
        let mut c2_cis = mk_var(11, 5, b"G", "het", b"A", None, Some(50.0));
        c2_cis.phased = true;
        c2_cis.phase_set = Some(10);
        c2_cis.het_hap = 1; // 0|1 (cis)
        let mut c2_trans = c2_cis.clone();
        c2_trans.het_hap = 0; // 1|0 (trans)

        // Default mode matches both cis and trans
        let res_def_trans = eval_whole_phased(base.clone(), vec![c1.clone(), c2_trans.clone()], ref_seq, false, false);
        assert_eq!(res_def_trans.base_matched_ids, vec![1]);
        assert_eq!(res_def_trans.call_tp_ids, vec![10, 11]);

        // --phase-strict matches cis, rejects trans
        let res_cis = eval_whole_phased(base.clone(), vec![c1.clone(), c2_cis], ref_seq, false, true);
        assert_eq!(res_cis.base_matched_ids, vec![1]);
        assert_eq!(res_cis.call_tp_ids, vec![10, 11]);

        let res_trans = eval_whole_phased(base, vec![c1, c2_trans], ref_seq, false, true);
        assert!(res_trans.base_matched_ids.is_empty());
        assert_eq!(res_trans.base_fn_ids, vec![1]);
        assert_eq!(res_trans.call_fp_ids, vec![10, 11]);
    }

    #[test]
    fn ref_overlap_toggle_matches_rtg_default_vs_ref_overlap() {
        // Empirical RTG 3.13 ov3: raw [9,13) ACGT->TCGT + raw [11,12) G->T (disjoint after trimming).
        let ref_seq = b"GGGGGGGGGACGTGGGG";
        let base = vec![
            mk_var(1, 9, b"ACGT", "het", b"TCGT", None, None),
            mk_var(2, 11, b"G", "het", b"T", None, None),
        ];
        let calls = vec![
            mk_var(10, 9, b"ACGT", "het", b"TCGT", None, Some(50.0)),
            mk_var(11, 11, b"G", "het", b"T", None, Some(50.0)),
        ];
        let res_def = eval_whole_opts(base.clone(), calls.clone(), ref_seq, false, false, false);
        assert_eq!(res_def.base_matched_ids.len(), 1, "default forbids raw REF overlap");
        assert_eq!(res_def.base_fn_ids.len(), 1);
        assert_eq!(res_def.call_fp_ids.len(), 1);

        let res_ov = eval_whole_opts(base, calls, ref_seq, false, false, true);
        assert_eq!(res_ov.base_matched_ids, vec![1, 2], "--ref-overlap allows both");
        assert!(res_ov.base_fn_ids.is_empty());
        assert!(res_ov.call_fp_ids.is_empty());
    }

    #[test]
    fn default_mode_allows_anchor_touching_del_and_ins() {
        // Real HG002 pattern: chr1:98445410 TAA>T (raw [10,13)) + chr1:98445412 A>ATTC (anchor A at 12,
        // leading-prefix-trimmed insertion starts at 13 >= 13 -> allowed in default mode).
        let ref_seq = b"GGGGGGGGGGTAAATTTT";
        let base = vec![
            mk_var(1, 10, b"TAA", "het", b"T", None, None),
            mk_var(2, 12, b"A", "het", b"ATTC", None, None),
        ];
        let calls = vec![
            mk_var(10, 10, b"TAA", "het", b"T", None, Some(50.0)),
            mk_var(11, 12, b"A", "het", b"ATTC", None, Some(50.0)),
        ];
        let res_def = eval_whole_opts(base, calls, ref_seq, false, false, false);
        assert_eq!(res_def.base_matched_ids, vec![1, 2], "anchor-touching del+ins allowed in default");
        assert!(res_def.base_fn_ids.is_empty());
        assert!(res_def.call_fp_ids.is_empty());
    }
}
