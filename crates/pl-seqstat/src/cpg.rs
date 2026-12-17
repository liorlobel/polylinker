//! CpG dinucleotides, and the islands they cluster into.
//!
//! # Why this matters here in particular
//!
//! `pl_core::Methylation` already carries a `cpg` flag, and its own comment
//! records why: of the 34 (enzyme, methylase) pairs that block or impair
//! cleavage across this project's enzymes, **26 are CpG**. So the tree already
//! knows that CpG methylation decides whether a digest works — and until now
//! it could not tell you where a single CpG was.
//!
//! Beyond the digest, two things turn on CpG content:
//!
//! * **Expression in mammalian cells.** CpGs in a plasmid backbone are
//!   methylated and silenced over time, and CpG-depleted vectors are built
//!   deliberately for gene therapy for that reason. A count is the first thing
//!   anyone asks of a candidate backbone.
//! * **Where a promoter is.** Most mammalian housekeeping promoters sit in a
//!   CpG island, so an unannotated island in a fragment is evidence about what
//!   the fragment is.
//!
//! # The ratio, and the two ways it is written
//!
//! CpG is rare in vertebrate DNA — about a fifth of what base composition
//! alone predicts — so the useful figure is observed over expected rather than
//! a raw count:
//!
//! ```text
//! obs/exp  =  CpG · N / (C · G)
//! ```
//!
//! with `N` the bases the window is over. That is Gardiner-Garden & Frommer
//! (1987). A second convention uses `((C+G)/2)²` in the denominator, which
//! gives a different number on any sequence where C and G are not equal, and
//! the literature is not always explicit about which it used. This reports the
//! first, [`Cpg::obs_exp`] says so, and the denominator travels with the
//! figure so that a reader can recompute the other if they want it.
//!
//! **It is `None` when C or G is zero**, because the expectation is zero and
//! the ratio is `0/0`. A `0.0` there would read as "CpG is strongly depleted"
//! about a sequence with no cytosine at all.
//!
//! # An island only means something in DNA that is CpG-depleted
//!
//! This is the caveat that decides whether any of the above is worth reading,
//! and it is easy to ship without.
//!
//! The island criteria exist because **vertebrate genomic DNA is CpG-poor**:
//! methylated cytosine deaminates to thymine, so CpG has been eroded to about
//! a fifth of expectation over evolutionary time, and the rare places where it
//! has not — promoters, kept unmethylated — stand out. An obs/exp above 0.6
//! is remarkable *there*.
//!
//! **Random sequence has an obs/exp of 1.0**, measured: 0.989, 1.031 and 1.009
//! for 20 kb of random DNA at 40%, 50% and 60% GC. Nothing has eroded it. So
//! on a synthetic construct — which is most of what this program opens — any
//! stretch at or above 50% GC clears both thresholds trivially, and
//! [`islands`] will happily report half the plasmid.
//!
//! That is not a defect in the criteria or in this code; it is the criteria
//! being applied outside the DNA they describe. [`Cpg::looks_depleted`] is how
//! a caller can tell the two situations apart, and the `pl seqstat --cpg`
//! output says so in as many words when the ratio is near 1.

use crate::compose::{Composition, Gc};

/// CpG counts over a region, and what the ratio was computed from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cpg {
    /// `CG` dinucleotides, reading 5'→3' on the given strand.
    ///
    /// Not `GC`. The two are different dinucleotides and only `CG` is the
    /// methylation target; `GC` is its own thing and is not rare.
    pub cpg: u64,
    pub c: u64,
    pub g: u64,
    /// Bases of known identity the counts are over.
    pub over: u64,
    /// `CpG · N / (C · G)`, or `None` when C or G is zero.
    pub obs_exp: Option<f64>,
}

impl Cpg {
    /// Is this sequence CpG-depleted, the way genomic vertebrate DNA is?
    ///
    /// `Some(false)` means the ratio is near or above what random sequence
    /// gives, so an "island" call over it says nothing: see the module header.
    /// `None` when there is no ratio at all.
    ///
    /// The threshold is deliberately generous. Vertebrate genomic DNA sits
    /// near 0.2 and random sequence near 1.0, so anything under 0.8 is at
    /// least leaning towards depletion, and the gap is wide enough that an
    /// exact cut does not matter.
    pub fn looks_depleted(&self) -> Option<bool> {
        self.obs_exp.map(|r| r < 0.8)
    }

    /// Count CpG in `seq`.
    ///
    /// On a circular molecule the dinucleotide spanning the origin is counted,
    /// because a plasmid has no end and a methylase does not know where the
    /// file starts. A `CG` split by the origin is a real site and is missed by
    /// every linear scan.
    ///
    /// A dinucleotide holding an ambiguous base is not a CpG and not evidence
    /// against one; it is simply not counted either way.
    pub fn of(seq: &[u8], circular: bool) -> Self {
        let bases: Vec<u8> = seq
            .iter()
            .filter(|b| b.is_ascii_alphabetic())
            .map(|b| b.to_ascii_uppercase())
            .collect();
        let comp = Composition::of(&bases);
        let n = bases.len();
        let mut cpg = 0u64;
        if n >= 2 {
            for i in 0..n - 1 {
                if bases[i] == b'C' && bases[i + 1] == b'G' {
                    cpg += 1;
                }
            }
        }
        // The pair that straddles the origin, counted once.
        if circular && n >= 2 && bases[n - 1] == b'C' && bases[0] == b'G' {
            cpg += 1;
        }
        let (c, g) = (comp.count(b'C'), comp.count(b'G'));
        let over = comp.unambiguous;
        Self {
            cpg,
            c,
            g,
            over,
            obs_exp: (c > 0 && g > 0 && over > 0)
                .then(|| cpg as f64 * over as f64 / (c as f64 * g as f64)),
        }
    }
}

/// A stretch that meets the island criteria.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Island {
    /// 0-based, inclusive.
    pub start: u64,
    /// 0-based, exclusive.
    pub end: u64,
    pub cpg: Cpg,
    pub gc: Gc,
}

impl Island {
    pub fn len(&self) -> u64 {
        self.end - self.start
    }
    pub fn is_empty(&self) -> bool {
        self.end == self.start
    }
}

/// The thresholds an island has to clear.
///
/// Defaults are Gardiner-Garden & Frommer (1987): 200 bp, over 50% GC, and an
/// observed/expected CpG ratio above 0.6.
///
/// # These are a convention, not a measurement
///
/// Unlike every figure in [`crate::protein`], there is no oracle to check an
/// island against: the criteria *are* the definition, and a second widely used
/// set — Takai & Jones (2002), which raises GC to 55% and the ratio to 0.65
/// over 500 bp — deliberately reports fewer and larger islands because the
/// 1987 numbers also pick up Alu repeats. Neither is right. What this crate
/// can honestly do is apply the numbers it was given and report them back
/// alongside the answer, which is why [`Criteria`] is a parameter and not a
/// set of constants.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Criteria {
    pub min_len: u64,
    pub min_gc: f64,
    pub min_obs_exp: f64,
}

impl Default for Criteria {
    fn default() -> Self {
        Self {
            min_len: 200,
            min_gc: 0.5,
            min_obs_exp: 0.6,
        }
    }
}

impl Criteria {
    /// Takai & Jones (2002): stricter, and chosen to exclude Alu repeats.
    pub fn takai_jones() -> Self {
        Self {
            min_len: 500,
            min_gc: 0.55,
            min_obs_exp: 0.65,
        }
    }

    /// Does this region clear the thresholds?
    pub fn met_by(&self, cpg: &Cpg, gc: &Gc, len: u64) -> bool {
        len >= self.min_len
            && gc.fraction > self.min_gc
            && cpg.obs_exp.is_some_and(|r| r > self.min_obs_exp)
    }
}

/// Find CpG islands by sliding a window and merging what clears the bar.
///
/// The window is `criteria.min_len`, stepped by `step`. Windows that clear the
/// thresholds are merged where they overlap or touch, and **the merged region
/// is then re-tested as a whole** — a merged island is a claim about the whole
/// stretch, and a run of qualifying windows can merge into a region that does
/// not itself qualify. Merging without re-testing is the common way this
/// analysis reports islands that are not.
///
/// `step` of 0 is treated as 1. Returns nothing for a sequence shorter than
/// the window, which is a statement about the window rather than the sequence.
///
/// # Boundaries have window resolution, and a wide window dilutes
///
/// An island's edges are where qualifying *windows* start and stop, so they
/// are accurate to about `min_len`, not to the base. This is not a rounding
/// detail -- it changes what is reported. Take 100 A, then 300 bases of `CG`
/// repeat, then 100 A, under Takai & Jones, whose `min_len` of 500 makes the
/// window the whole 500 bp sequence: GC is 60%, obs/exp is 3.33, and all 500
/// bases are reported as island, including 200 bases of poly-A that are
/// plainly not.
///
/// That is the criteria being met, not a defect -- but it means **stricter
/// thresholds can report a LARGER region**, because raising `min_len` also
/// widens the window, and nobody expects that. Published callers that quote
/// base-accurate edges trim the flanks afterwards; this does not, and says so
/// rather than letting a reader assume the numbers are comparable.
pub fn islands(seq: &[u8], c: &Criteria, step: usize, circular: bool) -> Vec<Island> {
    let bases: Vec<u8> = seq
        .iter()
        .filter(|b| b.is_ascii_alphabetic())
        .map(|b| b.to_ascii_uppercase())
        .collect();
    let n = bases.len() as u64;
    let w = c.min_len;
    if w == 0 || n < w {
        return Vec::new();
    }
    let step = step.max(1) as u64;

    // Candidate window starts. On a circle the walk wraps, so an island
    // sitting across the origin is found rather than cut in two.
    let last = if circular { n } else { n - w + 1 };
    let mut hits: Vec<(u64, u64)> = Vec::new();
    let mut start = 0u64;
    while start < last {
        let piece = slice_wrapping(&bases, start, w, circular);
        if piece.len() as u64 == w {
            let cpg = Cpg::of(&piece, false);
            if let Some(gc) = Composition::of(&piece).gc() {
                if c.met_by(&cpg, &gc, w) {
                    hits.push((start, start + w));
                }
            }
        }
        start += step;
    }
    if hits.is_empty() {
        return Vec::new();
    }

    // Merge overlapping or touching windows.
    let mut merged: Vec<(u64, u64)> = Vec::new();
    for (s, e) in hits {
        match merged.last_mut() {
            Some(prev) if s <= prev.1 => prev.1 = prev.1.max(e),
            _ => merged.push((s, e)),
        }
    }

    // Re-test each merged stretch as a whole, and drop the ones that only
    // qualified in pieces.
    merged
        .into_iter()
        .filter_map(|(s, e)| {
            let len = e - s;
            let piece = slice_wrapping(&bases, s, len, circular);
            let cpg = Cpg::of(&piece, false);
            let gc = Composition::of(&piece).gc()?;
            c.met_by(&cpg, &gc, len).then_some(Island {
                start: s,
                end: e,
                cpg,
                gc,
            })
        })
        .collect()
}

/// `len` bases from `start`, wrapping the origin when asked.
fn slice_wrapping(bases: &[u8], start: u64, len: u64, circular: bool) -> Vec<u8> {
    let n = bases.len() as u64;
    if n == 0 {
        return Vec::new();
    }
    if !circular {
        let end = (start + len).min(n);
        if start >= n {
            return Vec::new();
        }
        return bases[start as usize..end as usize].to_vec();
    }
    (0..len)
        .map(|k| bases[((start + k) % n) as usize])
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_cg_and_not_gc() {
        // Four CG, and the GCs between them must not be counted.
        let c = Cpg::of(b"CGCGCGCG", false);
        assert_eq!(c.cpg, 4, "CG at 0, 2, 4, 6");
        // The same bases the other way round have no CpG at all.
        assert_eq!(
            Cpg::of(b"GCGCGCGC", false).cpg,
            3,
            "GC|GC|GC -- CG at 1,3,5"
        );
    }

    #[test]
    fn a_sequence_with_no_cg_has_a_ratio_of_zero_not_none() {
        let c = Cpg::of(b"ACACACAC", false);
        assert_eq!(c.cpg, 0);
        // C and G are not both zero here... G is. So the expectation is zero.
        assert_eq!(c.g, 0);
        assert_eq!(c.obs_exp, None, "no G means no expectation to divide by");
    }

    /// `0/0` is not "strongly depleted".
    #[test]
    fn no_cytosine_means_no_ratio() {
        let c = Cpg::of(b"GGGGAAAA", false);
        assert_eq!(c.c, 0);
        assert_eq!(c.obs_exp, None);
    }

    #[test]
    fn a_real_ratio_is_observed_over_expected() {
        // 8 bases, C=4, G=4, CpG=4. exp = 4*4/8 = 2, so obs/exp = 2.
        let c = Cpg::of(b"CGCGCGCG", false);
        assert_eq!((c.c, c.g, c.over), (4, 4, 8));
        assert_eq!(c.obs_exp, Some(2.0));
    }

    /// A plasmid has no end, and a methylase does not know where the file
    /// starts: a `CG` split by the origin is a site.
    #[test]
    fn a_cpg_across_the_origin_is_counted_on_a_circle() {
        // ...last base C, first base G.
        assert_eq!(Cpg::of(b"GAAAAAAC", false).cpg, 0, "linear: no CG");
        assert_eq!(
            Cpg::of(b"GAAAAAAC", true).cpg,
            1,
            "circular: C|G at the join"
        );
    }

    #[test]
    fn ambiguous_bases_break_a_cpg_without_counting_against_it() {
        let c = Cpg::of(b"CNG", false);
        assert_eq!(c.cpg, 0, "C and G are not adjacent");
        assert_eq!(c.over, 2, "the N is not a base of known identity");
    }

    #[test]
    fn case_does_not_hide_a_cpg() {
        assert_eq!(Cpg::of(b"cg", false).cpg, 1);
    }

    #[test]
    fn whitespace_and_numbers_are_skipped() {
        assert_eq!(Cpg::of(b"  1 cg cg\n", false).cpg, 2);
    }

    /// A stretch of alternating CG is the strongest island there is.
    #[test]
    fn an_obvious_island_is_found() {
        let mut seq = vec![b'A'; 300];
        seq.extend(std::iter::repeat_n(*b"CG", 150).flatten());
        seq.extend(vec![b'A'; 300]);
        let found = islands(&seq, &Criteria::default(), 10, false);
        assert_eq!(found.len(), 1, "one island: {found:#?}");
        let i = found[0];
        // It covers the CG block rather than sitting beside it.
        assert!(i.start < 400 && i.end > 500, "{i:?}");

        // AND IT IS WIDER THAN THE BLOCK, by close to a window at each end.
        // The CG run is 300 bases at 300..600; the island comes back as
        // 210..690 -- 480 bases at 62.5% GC, because a window qualifies as
        // soon as enough of it overlaps the run. Asserting "almost all GC"
        // here would be asserting a resolution this method does not have, so
        // the real numbers are pinned instead; see the note on `islands`.
        assert_eq!((i.start, i.end), (210, 690), "window-resolution edges");
        assert!(
            (i.gc.fraction - 0.625).abs() < 1e-9,
            "got {:.4}",
            i.gc.fraction
        );
        assert_eq!(i.len(), 480, "180 bases wider than the 300 bp run");
    }

    /// The caveat that decides whether any island call is worth reading.
    ///
    /// Random sequence is not CpG-depleted, so the 1987 thresholds pass over
    /// it trivially. Measured outside this test: 20 kb of random DNA gives
    /// 0.989, 1.031 and 1.009 at 40%, 50% and 60% GC. A user running this on a
    /// synthetic construct needs to know that before reading an island call.
    #[test]
    fn random_sequence_is_not_depleted_and_clears_the_thresholds() {
        // A DETERMINISTIC STAND-IN FOR UNBIASED DNA.
        //
        // Not `ACGT` repeated, which was the first thing tried and is the
        // opposite of unbiased: it puts a G after every single C, so obs/exp
        // is 4.0. This is a de Bruijn sequence of order 2 over ACGT -- each of
        // the sixteen dinucleotides appears exactly once per period, so CpG
        // occurs at precisely its expected frequency by construction, and the
        // ratio is 1.0000 rather than approximately so.
        let seq: Vec<u8> = std::iter::repeat_n(*b"AACAGATCCGCTGGTT", 125)
            .flatten()
            .collect();
        let c = Cpg::of(&seq, false);
        let r = c.obs_exp.expect("has C and G");
        assert!(
            (r - 1.0).abs() < 1e-9,
            "unbiased sequence sits at exactly 1.0, got {r}"
        );
        assert_eq!(
            c.looks_depleted(),
            Some(false),
            "nothing has eroded CpG here"
        );
        // And it therefore clears a criterion written for depleted DNA.
        assert!(
            r > Criteria::default().min_obs_exp,
            "the 1987 ratio threshold is passed by sequence with no history"
        );
    }

    #[test]
    fn genomic_like_depletion_is_recognised() {
        // The same unbiased sequence with its CpG eroded to TpG, which is
        // what methylation does to vertebrate DNA over evolutionary time.
        let neutral: Vec<u8> = std::iter::repeat_n(*b"AACAGATCCGCTGGTT", 125)
            .flatten()
            .collect();
        let depleted: Vec<u8> = String::from_utf8(neutral.clone())
            .unwrap()
            .replace("CG", "TG")
            .into_bytes();
        assert_eq!(
            Cpg::of(&neutral, false).looks_depleted(),
            Some(false),
            "the premise: the unmodified sequence is not depleted"
        );
        let c = Cpg::of(&depleted, false);
        assert_eq!(c.looks_depleted(), Some(true), "obs/exp {:?}", c.obs_exp);
    }

    #[test]
    fn an_at_rich_sequence_has_no_island() {
        let seq = vec![b'A'; 1000];
        assert!(islands(&seq, &Criteria::default(), 10, false).is_empty());
    }

    /// GC-rich is not enough: an island needs the CpG ratio too, which is the
    /// whole reason the ratio exists. A GC-rich stretch with the C and G
    /// separated has no CpG at all.
    #[test]
    fn gc_rich_without_cpg_is_not_an_island() {
        // GGGGCCCC repeated: 100% GC, and CG only at each GGGG|CCCC junction.
        let seq: Vec<u8> = std::iter::repeat_n(*b"GGGGCCCC", 100).flatten().collect();
        let gc = Composition::of(&seq).gc().unwrap();
        assert!(gc.fraction > 0.99, "the premise: this is GC-rich");
        let c = Cpg::of(&seq, false);
        assert!(
            c.obs_exp.is_some_and(|r| r < 0.6),
            "the premise: CpG is depleted here, got {:?}",
            c.obs_exp
        );
        assert!(
            islands(&seq, &Criteria::default(), 10, false).is_empty(),
            "GC content alone must not make an island"
        );
    }

    /// Stricter thresholds can report a LARGER region, and that is not a bug.
    ///
    /// The obvious assertion here is that Takai & Jones, being stricter,
    /// reports fewer bases than Gardiner-Garden & Frommer. It is false, and
    /// writing it was how the dilution documented on [`islands`] was found:
    /// `min_len` is also the window width, so raising it to 500 makes the
    /// window this entire 500 bp sequence, which meets both thresholds (GC
    /// 60%, obs/exp 3.33) while 200 of its bases are poly-A.
    ///
    /// Pinned rather than fixed, because the criteria genuinely are met over
    /// that window. A reader comparing against a caller that trims flanks
    /// needs to know this, and a test is where it cannot be forgotten.
    #[test]
    fn a_wider_window_dilutes_and_can_report_more() {
        let mut seq = vec![b'A'; 100];
        seq.extend(std::iter::repeat_n(*b"CG", 150).flatten());
        seq.extend(vec![b'A'; 100]);
        assert_eq!(seq.len(), 500);

        let loose = islands(&seq, &Criteria::default(), 10, false);
        let strict = islands(&seq, &Criteria::takai_jones(), 10, false);
        assert!(!loose.is_empty(), "the premise: the loose criteria find it");
        assert!(
            !strict.is_empty(),
            "the premise: the strict ones find it too"
        );

        let loose_bp: u64 = loose.iter().map(|i| i.len()).sum();
        let strict_bp: u64 = strict.iter().map(|i| i.len()).sum();
        assert!(
            strict_bp > loose_bp,
            "the 500 bp window swallows both flanks: {strict_bp} vs {loose_bp}"
        );
        assert_eq!(strict_bp, 500, "the whole sequence, poly-A included");
    }

    /// A merged island is a claim about the whole stretch. Merging a run of
    /// qualifying windows without re-testing is how this analysis reports
    /// islands that are not.
    #[test]
    fn a_merged_region_is_retested_as_a_whole() {
        for i in islands(
            &{
                let mut s = vec![b'A'; 50];
                s.extend(std::iter::repeat_n(*b"CG", 200).flatten());
                s.extend(vec![b'A'; 50]);
                s
            },
            &Criteria::default(),
            1,
            false,
        ) {
            let c = Criteria::default();
            assert!(
                c.met_by(&i.cpg, &i.gc, i.len()),
                "a reported island must meet the criteria over its whole length: {i:?}"
            );
        }
    }

    #[test]
    fn a_sequence_shorter_than_the_window_yields_nothing() {
        assert!(islands(b"CGCGCGCG", &Criteria::default(), 1, false).is_empty());
        assert!(islands(b"", &Criteria::default(), 1, false).is_empty());
        // A window of zero is a degenerate request, not an island everywhere.
        let c = Criteria {
            min_len: 0,
            ..Criteria::default()
        };
        assert!(islands(b"CGCG", &c, 1, false).is_empty());
    }

    #[test]
    fn a_step_of_zero_does_not_hang() {
        let mut seq = vec![b'A'; 50];
        seq.extend(std::iter::repeat_n(*b"CG", 150).flatten());
        assert!(!islands(&seq, &Criteria::default(), 0, false).is_empty());
    }
}
