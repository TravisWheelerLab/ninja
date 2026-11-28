//! Byte-indexed protein sequences, the scoredist correction, and the two
//! ways of summing a pair's dissimilarities.

#[cfg(test)]
use super::bl45::BL45;
use super::gaps::{self, RunState};
#[cfg(target_arch = "aarch64")]
use super::protein_neon as simd;
#[cfg(target_arch = "x86_64")]
use super::protein_simd as simd;
use crate::alphabet::{Alphabet, Correction};

/// Index used for gaps and non-standard residues.
const OTHER: u8 = 20;

/// Class of each residue, in [`super::submat::RESIDUES`] order, for the
/// sixteen-class kernel: glutamine, glutamate and lysine share a class, as
/// do isoleucine, methionine and valine, so that a class fits four bits.
const CLASS: [u8; 20] = [0, 1, 2, 3, 4, 5, 5, 6, 7, 8, 9, 5, 8, 10, 11, 12, 13, 14, 15, 8];

/// Class code of a gap or non-standard residue: the high bit marks it.
const GAP_CLASS: u8 = 0x80;

/// Background composition per mille, in residue order, which weights the
/// residue pairs averaged into a class pair's score.
const BACKGROUND_PERMILLE: [u32; 20] =
    [74, 42, 44, 59, 33, 58, 37, 74, 29, 38, 76, 72, 18, 40, 50, 81, 62, 13, 33, 68];

/// How a pair's dissimilarities are summed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ProteinKernel {
    /// The exact table, summed in eight single-precision lanes and gathered
    /// eight sites at a time where the machine has AVX2.
    #[default]
    Exact,
    /// The twenty residues merged into sixteen classes and their scores
    /// quantized to a byte, so that a pair's score is one byte shuffle from
    /// a 16-byte table. Faster on machines without AVX2, such as Apple
    /// Silicon, and no faster with it; moves about one in a hundred splits.
    Classes16,
}

/// The sixteen-class table: `off[tri(min) + max]` for a pair of distinct
/// classes (entries 1 to 120) and `diag[class]` for a pair of equal ones,
/// which a merged class makes nonzero.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ClassTable {
    pub off: [u8; 128],
    pub diag: [u8; 16],
}

/// Triangular offsets by class, `(29 - c) * c / 2`, for the shuffle kernels.
pub(crate) const TRI: [u8; 16] = {
    let mut t = [0u8; 16];
    let mut c = 0;
    while c < 16 {
        t[c] = ((29 - c) * c / 2) as u8;
        c += 1;
    }
    t
};

/// Alignment rows as residue indices, plus the padded dissimilarity table.
#[derive(Debug, Clone)]
pub struct PackedProtein {
    kernel: ProteinKernel,
    width: usize,
    /// `idx[i * width ..][..width]`: 0..19 for standard residues, 20 otherwise.
    idx: Vec<u8>,
    /// 21x21 table, row-major; row and column 20 are zero.
    table: Vec<f32>,
    /// One bit per site, set for standard residues.
    words1: usize,
    valid1: Vec<u64>,
    /// Sixteen-class kernel: class codes per row, padded with gaps to a
    /// multiple of 32 columns, and the byte table with its units per
    /// dissimilarity.
    cwidth: usize,
    cls: Vec<u8>,
    classes: Box<ClassTable>,
    scale: f32,
}

impl PackedProtein {
    /// Index sequences and pad the dissimilarity table (row and column
    /// 20 stay zero for gaps and non-standard residues).
    pub fn new(seqs: &[Vec<u8>], dissim: &[[f32; 20]; 20], kernel: ProteinKernel) -> Self {
        let width = seqs.first().map_or(0, |s| s.len());
        let lookup = Alphabet::Amino.index_table();
        let words1 = width.div_ceil(64).max(1);
        let cwidth = width.div_ceil(32) * 32;
        let mut idx = Vec::with_capacity(seqs.len() * width);
        let mut valid1 = vec![0u64; seqs.len() * words1];
        let classes16 = kernel == ProteinKernel::Classes16;
        let mut cls = if classes16 { vec![GAP_CLASS; seqs.len() * cwidth] } else { Vec::new() };
        for (i, s) in seqs.iter().enumerate() {
            for (pos, &c) in s.iter().enumerate() {
                let code = lookup[c as usize].unwrap_or(OTHER);
                idx.push(code);
                if code != OTHER {
                    valid1[i * words1 + pos / 64] |= 1u64 << (pos % 64);
                    if classes16 {
                        cls[i * cwidth + pos] = CLASS[code as usize];
                    }
                }
            }
        }
        let mut table = vec![0f32; 21 * 21];
        for a in 0..20 {
            for b in 0..20 {
                table[a * 21 + b] = dissim[a][b];
            }
        }
        let (classes, scale) = class_table(dissim);
        PackedProtein {
            kernel,
            width,
            idx,
            table,
            words1,
            valid1,
            cwidth,
            cls,
            classes: Box::new(classes),
            scale,
        }
    }

    /// `(mismatches, comparable sites, gap openings)` for the onegap
    /// distance.
    #[inline]
    pub fn count_onegap(&self, a: usize, b: usize) -> (u32, u32, u32) {
        let (sa, sb) = self.rows(a, b);
        let mut mismatches = 0u32;
        let mut sites = 0u32;
        for (&x, &y) in sa.iter().zip(sb) {
            let both = (x != OTHER) & (y != OTHER);
            sites += both as u32;
            mismatches += (both & (x != y)) as u32;
        }
        let w1 = self.words1;
        let va = &self.valid1[a * w1..(a + 1) * w1];
        let vb = &self.valid1[b * w1..(b + 1) * w1];
        let mut state = RunState::default();
        let mut openings = 0;
        for k in 0..w1 {
            let real = gaps::real_mask(k, self.width);
            openings += gaps::openings_word(va[k], vb[k], !va[k] & !vb[k] & real, &mut state);
        }
        (mismatches, sites, openings)
    }

    /// `(summed dissimilarity, comparable sites)` for a pair, by the kernel
    /// chosen. The sixteen-class kernel's sum is its byte total divided by
    /// the units per dissimilarity.
    #[inline]
    pub fn score(&self, a: usize, b: usize) -> (f32, u32) {
        match self.kernel {
            ProteinKernel::Exact => self.score_exact(a, b),
            ProteinKernel::Classes16 => {
                let (q, sites) = self.score_classes(a, b);
                (q as f32 / self.scale, sites)
            }
        }
    }

    /// The exact table, summed in eight single-precision lanes: lane `k`
    /// takes the sites congruent to `k` modulo 8, then the lanes are added
    /// in order and the last sites one by one. Where the machine has AVX2
    /// the lanes are gathered eight sites at a time; the portable loop adds
    /// in the same order, so the result does not depend on the machine.
    #[inline]
    pub fn score_exact(&self, a: usize, b: usize) -> (f32, u32) {
        let (sa, sb) = self.rows(a, b);
        #[cfg(target_arch = "x86_64")]
        if let Some(r) = simd::gather(sa, sb, &self.table) {
            return r;
        }
        score_exact_portable(sa, sb, &self.table)
    }

    /// `(byte total, comparable sites)` over the sixteen-class table,
    /// through the shuffle kernel where the machine has SSSE3 or NEON and
    /// otherwise the portable loop over the same integers.
    #[inline]
    pub fn score_classes(&self, a: usize, b: usize) -> (u64, u32) {
        let w = self.cwidth;
        let ca = &self.cls[a * w..(a + 1) * w];
        let cb = &self.cls[b * w..(b + 1) * w];
        #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
        if let Some(r) = simd::classes(ca, cb, &self.classes) {
            return r;
        }
        score_classes_portable(ca, cb, &self.classes)
    }

    #[inline]
    fn rows(&self, a: usize, b: usize) -> (&[u8], &[u8]) {
        let w = self.width;
        (&self.idx[a * w..(a + 1) * w], &self.idx[b * w..(b + 1) * w])
    }
}

/// The eight-lane sum without SIMD.
#[inline]
pub(crate) fn score_exact_portable(sa: &[u8], sb: &[u8], table: &[f32]) -> (f32, u32) {
    let n = sa.len();
    let main = n - n % 8;
    let mut lanes = [0f32; 8];
    let mut gaps = 0u32;
    for (cx, cy) in sa[..main].chunks_exact(8).zip(sb[..main].chunks_exact(8)) {
        for k in 0..8 {
            let (x, y) = (cx[k] as usize, cy[k] as usize);
            lanes[k] += table[x * 21 + y];
            gaps += ((x == 20) | (y == 20)) as u32;
        }
    }
    finish(lanes, gaps, main, sa, sb, table)
}

/// The lane reduction and the tail after the eight-lane loop, shared by
/// the gather kernel and the portable loop so that both add in one order.
#[inline]
pub(crate) fn finish(
    lanes: [f32; 8],
    gaps: u32,
    main: usize,
    sa: &[u8],
    sb: &[u8],
    table: &[f32],
) -> (f32, u32) {
    let mut sum = 0f32;
    for lane in lanes {
        sum += lane;
    }
    let mut sites = main as u32 - gaps;
    for j in main..sa.len() {
        let (x, y) = (sa[j] as usize, sb[j] as usize);
        sum += table[x * 21 + y];
        sites += ((x != 20) & (y != 20)) as u32;
    }
    (sum, sites)
}

/// Index of a pair of distinct classes, `tri(min) + max`, from 1 to 120.
#[inline]
fn class_index(x: u8, y: u8) -> usize {
    debug_assert_ne!(x, y);
    let (mn, mx) = if x <= y { (x, y) } else { (y, x) };
    TRI[mn as usize] as usize + mx as usize
}

/// The sixteen-class table and its units per dissimilarity. A class
/// pair's value is the mean of its residue pairs' dissimilarities, weighted
/// by background composition, scaled so that the largest is 255.
fn class_table(dissim: &[[f32; 20]; 20]) -> (ClassTable, f32) {
    // slots 1..=120 for distinct pairs, 128 + class for equal ones
    let mut sum = [0f64; 144];
    let mut weight = [0f64; 144];
    for a in 0..20 {
        for b in 0..20 {
            let (ca, cb) = (CLASS[a], CLASS[b]);
            let i = if ca == cb { 128 + ca as usize } else { class_index(ca, cb) };
            let w = (BACKGROUND_PERMILLE[a] * BACKGROUND_PERMILLE[b]) as f64;
            sum[i] += w * dissim[a][b] as f64;
            weight[i] += w;
        }
    }
    let mut value = [0f64; 144];
    let mut max = 0f64;
    for i in 0..144 {
        if weight[i] > 0.0 {
            value[i] = sum[i] / weight[i];
            max = max.max(value[i]);
        }
    }
    let scale = if max > 0.0 { 255.0 / max } else { 1.0 };
    let mut t = ClassTable { off: [0u8; 128], diag: [0u8; 16] };
    for i in 0..144 {
        let q = (value[i] * scale).round() as u8;
        if i < 128 {
            t.off[i] = q;
        } else {
            t.diag[i - 128] = q;
        }
    }
    (t, scale as f32)
}

/// The sixteen-class kernel's integers without SIMD: the same table,
/// index and gap rule as the shuffle kernels.
pub(crate) fn score_classes_portable(ca: &[u8], cb: &[u8], t: &ClassTable) -> (u64, u32) {
    let mut total = 0u64;
    let mut sites = 0u32;
    for (&x, &y) in ca.iter().zip(cb) {
        if (x | y) & GAP_CLASS != 0 {
            continue;
        }
        total += if x == y { t.diag[x as usize] } else { t.off[class_index(x, y)] } as u64;
        sites += 1;
    }
    (total, sites)
}

/// Apply the protein correction to a summed dissimilarity.
#[inline]
pub fn correct(sum: f32, sites: u32, corr: Correction) -> f32 {
    let maxscore = corr.max_distance();
    if sites == 0 {
        return maxscore;
    }
    let mut dist = sum / sites as f32;
    if corr == Correction::ScoreDist {
        dist = if dist < 0.91 { (-1.3 * (1.0 - dist as f64).ln()) as f32 } else { maxscore };
    }
    if dist < maxscore {
        dist
    } else {
        maxscore
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn exact(rows: &[Vec<u8>]) -> PackedProtein {
        PackedProtein::new(rows, &BL45, ProteinKernel::Exact)
    }

    #[test]
    fn identical_sequences_have_zero_distance() {
        let p = exact(&[b"ACDEFGHIK".to_vec(), b"ACDEFGHIK".to_vec()]);
        assert_eq!(p.score(0, 1), (0.0, 9));
        assert_eq!(correct(0.0, 9, Correction::ScoreDist), 0.0);
    }

    #[test]
    fn skips_gaps_and_unknowns() {
        let p = exact(&[b"A-XR".to_vec(), b"AR-N".to_vec()]);
        let (sum, sites) = p.score(0, 1);
        assert_eq!(sites, 2);
        assert!((sum - BL45[1][2]).abs() < 1e-7); // R vs N
    }

    #[test]
    fn saturation_gives_cap() {
        assert_eq!(correct(0.0, 0, Correction::ScoreDist), 3.0);
        assert_eq!(correct(0.95 * 4.0, 4, Correction::ScoreDist), 3.0);
        assert_eq!(correct(0.95 * 4.0, 4, Correction::None), 0.95);
    }

    /// Pseudo-random alignment rows over the residues plus gaps and X.
    fn random_rows(n: usize, width: usize, seed: u64) -> Vec<Vec<u8>> {
        let symbols = b"ARNDCQEGHILKMFPSTWYV-X";
        let mut s = seed;
        (0..n)
            .map(|_| {
                (0..width)
                    .map(|_| {
                        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                        symbols[((s >> 33) % symbols.len() as u64) as usize]
                    })
                    .collect()
            })
            .collect()
    }

    /// The SIMD path and the portable loop give the same bits, at every
    /// length modulo 8 and 16, since they add in the same order.
    #[test]
    fn exact_simd_and_portable_sums_are_identical() {
        for width in [1, 7, 8, 9, 15, 16, 17, 24, 25, 100, 301] {
            let rows = random_rows(6, width, width as u64);
            let p = exact(&rows);
            for a in 0..6 {
                for b in 0..6 {
                    let (sa, sb) = p.rows(a, b);
                    assert_eq!(p.score(a, b), score_exact_portable(sa, sb, &p.table), "width {width}");
                }
            }
        }
    }

    /// The eight-lane sum agrees with a site-order sum within rounding.
    #[test]
    fn lane_sum_agrees_with_site_order_sum() {
        for width in [1, 9, 100, 301] {
            let rows = random_rows(4, width, 99 + width as u64);
            let p = exact(&rows);
            for a in 0..4 {
                for b in 0..4 {
                    let (sa, sb) = p.rows(a, b);
                    let mut sum = 0f32;
                    let mut sites = 0u32;
                    for (&x, &y) in sa.iter().zip(sb) {
                        sum += p.table[x as usize * 21 + y as usize];
                        sites += ((x != OTHER) & (y != OTHER)) as u32;
                    }
                    let (got, n) = p.score(a, b);
                    assert_eq!(n, sites);
                    assert!((got - sum).abs() <= 1e-5 * sum.abs().max(1.0), "{got} vs {sum}");
                }
            }
        }
    }

    #[test]
    fn class_index_is_a_bijection_onto_1_to_120() {
        let mut seen = [false; 128];
        for x in 0..16u8 {
            for y in x + 1..16 {
                let i = class_index(x, y);
                assert!((1..=120).contains(&i) && !seen[i], "{x} {y} -> {i}");
                seen[i] = true;
                assert_eq!(class_index(y, x), i);
            }
        }
        assert_eq!(seen[1..=120].iter().filter(|&&b| b).count(), 120);
    }

    #[test]
    fn classes_simd_matches_its_portable_loop_and_counts_the_same_sites() {
        for width in [1, 15, 16, 17, 31, 32, 33, 64, 301] {
            let rows = random_rows(5, width, 1000 + width as u64);
            let p = PackedProtein::new(&rows, &BL45, ProteinKernel::Classes16);
            let e = exact(&rows);
            let w = p.cwidth;
            for a in 0..5 {
                for b in 0..5 {
                    let got = p.score_classes(a, b);
                    let want = score_classes_portable(
                        &p.cls[a * w..(a + 1) * w],
                        &p.cls[b * w..(b + 1) * w],
                        &p.classes,
                    );
                    assert_eq!(got, want, "width {width}");
                    assert_eq!(got.1, e.score(a, b).1, "sites, width {width}");
                    // and a mean dissimilarity near the exact one
                    if got.1 > 0 {
                        let (approx, exact) =
                            (p.score(a, b).0 / got.1 as f32, e.score(a, b).0 / got.1 as f32);
                        assert!((approx - exact).abs() < 0.5, "width {width}: {approx} vs {exact}");
                    }
                }
            }
        }
    }

    #[test]
    fn classes_of_one_residue_score_zero_against_themselves() {
        let (t, _) = class_table(&BL45);
        for c in [0usize, 1, 2, 3, 4, 6, 7, 9, 10, 11, 12, 13, 14, 15] {
            assert_eq!(t.diag[c], 0, "class {c}");
        }
        assert!(t.diag[5] > 0 && t.diag[8] > 0, "merged classes are not zero on the diagonal");
    }
}
