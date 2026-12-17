//! What the protein will weigh, what charge it carries, and how to quantify it.
//!
//! Everything here is arithmetic over [`crate::tables`], which is generated
//! from Biopython rather than typed. The formulae are named at each function
//! with whose measurement they are.
//!
//! # Why so much of this returns `Option`
//!
//! Because a protein sequence is allowed to contain letters that stand for
//! "something, but we do not know what". `X` is the common one, and `B` and `Z`
//! (asparagine-or-aspartate, glutamine-or-glutamate) appear in sequences
//! derived from older peptide chemistry. There is no honest mass for a residue
//! whose identity is unknown, and no honest hydropathy either.
//!
//! The alternative -- treating an unknown residue as weightless -- is worse
//! than refusing, because it produces a number that is wrong in a direction
//! nobody checks. A 500-residue protein with four `X`s comes out about 450 Da
//! light, which is a rounding error on a gel and a wrong answer on a mass
//! spectrometer.

use crate::tables;

/// A mass, and how much of the chain it did not account for.
///
/// `unweighed == 0` means `daltons` is the mass of the whole chain. Anything
/// else means it is a **lower bound**: the sum of the residues that have a
/// measured mass, plus one water, with `unweighed` residues left out. Callers
/// that print a mass are expected to print that count too when it is non-zero.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mass {
    /// Daltons. A lower bound when `unweighed` is non-zero.
    pub daltons: f64,
    /// Residues with no measured mass, and so not in `daltons`.
    pub unweighed: usize,
}

impl Mass {
    /// True when every residue in the chain was accounted for.
    pub fn complete(&self) -> bool {
        self.unweighed == 0
    }
}

/// An isoelectric point, and whether the search interval rather than the
/// protein decided it.
///
/// # The bound is not a detail
///
/// pI is found by bisecting pH until the net charge crosses zero, over the
/// interval \[4.05, 12\] -- below the pI of a chain of nothing but aspartate and
/// above that of a chain of nothing but arginine, which is the justification
/// Biopython gives and it is a sound one for any protein.
///
/// For a *peptide* it is not sound. A short, heavily acidic peptide titrates
/// below 4.05, and bisection cannot report what it cannot reach: the answer
/// comes back pinned at the edge. `at_bound` says so, because "pI 4.05" and "pI
/// at most 4.05" are different claims and only one of them is true.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pi {
    /// pH at which the modelled net charge is zero.
    pub ph: f64,
    /// The interval ran out before the charge crossed zero, so `ph` is the
    /// edge of the search and the true value is beyond it.
    pub at_bound: bool,
}

/// Molar extinction at 280 nm, both ways the cysteines can be.
///
/// Pace et al. (1995): only tryptophan, tyrosine and cystine absorb there, so
/// three counts determine the whole number.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Extinction {
    /// Every cysteine reduced -- free thiols, which do not absorb.
    pub reduced: f64,
    /// Every cysteine paired into cystines, `floor(cys / 2)` of them.
    ///
    /// The truthful upper case. A real protein is somewhere between the two,
    /// and which end it is near is a property of the buffer, not the sequence.
    pub cystine: f64,
    pub trp: usize,
    pub tyr: usize,
    pub cys: usize,
}

impl Extinction {
    /// Absorbance at 280 nm of a 1 g/L solution, i.e. `ε / M`.
    ///
    /// `None` when the protein has no W, Y or C -- it does not absorb at 280 nm
    /// and the answer is not "zero", it is "you cannot quantify this protein
    /// this way". A zero returned here would be divided into an absorbance by
    /// the next caller along.
    pub fn a280(&self, mass: &Mass, cystine: bool) -> Option<f64> {
        let e = if cystine { self.cystine } else { self.reduced };
        if e <= 0.0 || mass.daltons <= 0.0 || !mass.complete() {
            return None;
        }
        Some(e / mass.daltons)
    }
}

/// A mean, and the number of residues it is a mean of.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mean {
    pub value: f64,
    pub n: usize,
}

/// Everything this module can say about one chain of residues.
#[derive(Debug, Clone, PartialEq)]
pub struct ProteinStats {
    /// Letters examined: alphabetic, stops and whitespace excluded.
    pub length: usize,
    /// How many `*` were seen, wherever they were.
    ///
    /// Reported rather than skipped. A stop in the middle of a reading means
    /// the annotation is wrong or an insert is out of frame, and every number
    /// below it describes a protein that is not made.
    pub stops: usize,
    /// The reading ends in a stop, which is what a complete CDS should do.
    ///
    /// Kept apart from [`stops`](Self::stops) because the two mean opposite
    /// things: a trailing stop is the sequence being right, and any other stop
    /// is the sequence being wrong. A caller that prints `stops` as "internal
    /// stops" says "1 internal stop" about every correctly annotated CDS in
    /// existence -- which is alarming, false, and exactly what this field is
    /// here to prevent. Use [`internal_stops`](Self::internal_stops).
    pub trailing_stop: bool,
    /// Letters that are not one of the 22 with a measured mass.
    pub unknown: usize,
    /// Count per letter, indexed by `letter - b'A'`.
    pub counts: [usize; 26],
    pub average: Mass,
    pub monoisotopic: Mass,
    pub extinction: Extinction,
    /// Kyte & Doolittle (1982) grand average of hydropathy, over the residues
    /// that have a hydropathy value.
    ///
    /// `None` for an empty chain, and `n` below `length` when the chain holds
    /// pyrrolysine, selenocysteine or an ambiguity code -- none of which Kyte
    /// and Doolittle measured.
    pub gravy: Option<Mean>,
    /// Ikai (1980) aliphatic index: `A% + 2.9·V% + 3.9·(I% + L%)`, in mole
    /// percent over the residues that could be identified.
    pub aliphatic_index: Option<f64>,
    /// Guruprasad, Reddy & Pandit (1990) instability index, `10/L · Σ DIWV`.
    ///
    /// Below 40 the survey predicts a stable protein. `None` unless every
    /// residue is one of the twenty and the chain is at least two long: the
    /// table has no row for anything else, and a missing row reads as zero,
    /// which would pull the index towards stability.
    pub instability: Option<f64>,
    /// pH at which the modelled net charge is zero.
    pub pi: Option<Pi>,
}

/// Index of a residue letter, or `None` for anything that is not `A`-`Z`.
#[inline]
fn idx(b: u8) -> Option<usize> {
    let up = b.to_ascii_uppercase();
    if up.is_ascii_uppercase() {
        Some((up - b'A') as usize)
    } else {
        None
    }
}

/// Net charge of the modelled chain at a given pH.
///
/// Henderson-Hasselbalch per titratable group: the seven charged side chains
/// plus both termini. The partial charge of a basic group is
/// `1/(1 + 10^(pH − pK))` and of an acidic group `1/(1 + 10^(pK − pH))`.
///
/// `first` and `last` are the terminal residues, which shift the terminal pKs:
/// a chain ending in glutamate titrates its C-terminus differently from one
/// ending in glycine, and the measured values for those cases are in
/// [`tables::PK_N_TERMINAL`] and [`tables::PK_C_TERMINAL`].
pub fn charge_at_ph(counts: &[usize; 26], first: Option<u8>, last: Option<u8>, ph: f64) -> f64 {
    let n = |c: u8| counts[(c - b'A') as usize] as f64;

    let pk_nterm = first
        .and_then(|r| {
            tables::PK_N_TERMINAL
                .iter()
                .find(|(aa, _)| *aa == r.to_ascii_uppercase())
                .map(|(_, pk)| *pk)
        })
        .unwrap_or(tables::PK_N_TERMINUS);
    let pk_cterm = last
        .and_then(|r| {
            tables::PK_C_TERMINAL
                .iter()
                .find(|(aa, _)| *aa == r.to_ascii_uppercase())
                .map(|(_, pk)| *pk)
        })
        .unwrap_or(tables::PK_C_TERMINUS);

    let basic = |count: f64, pk: f64| count / (10f64.powf(ph - pk) + 1.0);
    let acidic = |count: f64, pk: f64| count / (10f64.powf(pk - ph) + 1.0);

    let positive = basic(1.0, pk_nterm)
        + basic(n(b'K'), tables::PK_LYS)
        + basic(n(b'R'), tables::PK_ARG)
        + basic(n(b'H'), tables::PK_HIS);
    let negative = acidic(1.0, pk_cterm)
        + acidic(n(b'D'), tables::PK_ASP)
        + acidic(n(b'E'), tables::PK_GLU)
        + acidic(n(b'C'), tables::PK_CYS)
        + acidic(n(b'Y'), tables::PK_TYR);

    positive - negative
}

/// Lowest pH the bisection will consider. Below the pI of a chain of aspartate.
pub const PI_MIN: f64 = 4.05;
/// Highest pH the bisection will consider. Above the pI of a chain of arginine.
pub const PI_MAX: f64 = 12.0;
/// The bisection stops once the bracket is this narrow.
pub const PI_TOLERANCE: f64 = 0.0001;
/// Where the bisection starts.
///
/// Not the midpoint of the interval, which would be 8.025. This is the value
/// Biopython starts from, and it is reproduced exactly because the whole point
/// of `xcheck_seqstat.py` is that the two agree to the tolerance; a different
/// start converges to the same root but not to the same last four digits.
pub const PI_START: f64 = 7.775;

/// pH at which the modelled net charge is zero, by bisection.
pub fn isoelectric_point(counts: &[usize; 26], first: Option<u8>, last: Option<u8>) -> Pi {
    let (mut lo, mut hi, mut ph) = (PI_MIN, PI_MAX, PI_START);
    while hi - lo > PI_TOLERANCE {
        if charge_at_ph(counts, first, last, ph) > 0.0 {
            lo = ph;
        } else {
            hi = ph;
        }
        ph = (lo + hi) / 2.0;
    }
    // The charge never crossed zero inside the interval, so the bisection has
    // walked to one end of it and `ph` is that end rather than a root.
    let at_bound = charge_at_ph(counts, first, last, PI_MIN) < 0.0
        || charge_at_ph(counts, first, last, PI_MAX) > 0.0;
    Pi { ph, at_bound }
}

impl ProteinStats {
    /// Everything computable about `residues`.
    ///
    /// Whitespace is skipped so a FASTA block can be handed in whole. `*` is
    /// counted as a stop and not as a residue. Any other non-alphabetic byte is
    /// ignored, which is what lets a sequence pasted out of a PDF work.
    pub fn of(residues: &[u8]) -> Self {
        let mut counts = [0usize; 26];
        let mut length = 0usize;
        let mut stops = 0usize;
        let (mut first, mut last) = (None, None);
        // The last `*` or residue seen, whichever came later, so that a
        // trailing stop can be told from one in the middle. Trailing
        // whitespace must not hide it, which is why this tracks the last
        // MEANINGFUL byte rather than looking at `residues.last()`.
        let mut ends_in_stop = false;

        for &b in residues {
            if b == b'*' {
                stops += 1;
                ends_in_stop = true;
                continue;
            }
            let Some(i) = idx(b) else { continue };
            counts[i] += 1;
            length += 1;
            ends_in_stop = false;
            let up = b.to_ascii_uppercase();
            if first.is_none() {
                first = Some(up);
            }
            last = Some(up);
        }

        // Masses: sum what has a measured mass, count what does not.
        let mut avg = 0.0;
        let mut mono = 0.0;
        let mut unweighed = 0usize;
        for (i, &c) in counts.iter().enumerate() {
            if c == 0 {
                continue;
            }
            if tables::RESIDUE_AVERAGE[i] == 0.0 {
                unweighed += c;
            } else {
                avg += tables::RESIDUE_AVERAGE[i] * c as f64;
                mono += tables::RESIDUE_MONOISOTOPIC[i] * c as f64;
            }
        }
        // One water for the chain, and only if there is a chain.
        if length > unweighed {
            avg += tables::WATER_AVERAGE;
            mono += tables::WATER_MONOISOTOPIC;
        }
        let average = Mass {
            daltons: avg,
            unweighed,
        };
        let monoisotopic = Mass {
            daltons: mono,
            unweighed,
        };

        let n = |c: u8| counts[(c - b'A') as usize];
        let (trp, tyr, cys) = (n(b'W'), n(b'Y'), n(b'C'));
        let reduced = trp as f64 * tables::EXT_TRP + tyr as f64 * tables::EXT_TYR;
        let extinction = Extinction {
            reduced,
            cystine: reduced + (cys / 2) as f64 * tables::EXT_CYSTINE,
            trp,
            tyr,
            cys,
        };

        // GRAVY, over the residues that have a hydropathy value.
        let mut hyd = 0.0;
        let mut hyd_n = 0usize;
        for (i, &c) in counts.iter().enumerate() {
            if c > 0 && tables::HYDROPATHY[i] != 0.0 {
                hyd += tables::HYDROPATHY[i] * c as f64;
                hyd_n += c;
            }
        }
        // Glycine's hydropathy is -0.4 and alanine's 1.8, so a zero in the
        // table means "not measured" and never "measured as zero" -- no residue
        // among the twenty has a hydropathy of exactly zero. Checked by
        // `no_residue_has_zero_hydropathy` below, because that is the
        // assumption this loop rests on.
        let gravy = (hyd_n > 0).then_some(Mean {
            value: hyd / hyd_n as f64,
            n: hyd_n,
        });

        // Aliphatic index, over residues that could be identified at all.
        let identified = length - unknown_count(&counts);
        let aliphatic_index = (identified > 0).then(|| {
            let pct = |c: u8| 100.0 * n(c) as f64 / identified as f64;
            pct(b'A') + 2.9 * pct(b'V') + 3.9 * (pct(b'I') + pct(b'L'))
        });

        let instability = instability_index(residues, length, &counts);
        let pi = (length > 0).then(|| isoelectric_point(&counts, first, last));

        Self {
            length,
            stops,
            trailing_stop: ends_in_stop,
            unknown: unknown_count(&counts),
            counts,
            average,
            monoisotopic,
            extinction,
            gravy,
            aliphatic_index,
            instability,
            pi,
        }
    }

    /// Stops with more reading after them.
    ///
    /// This is the number that means something is wrong. A CDS ending in a
    /// stop is a CDS written correctly; a stop anywhere else means the frame
    /// is off, the strand is wrong, or the annotation does not describe a
    /// protein at all.
    pub fn internal_stops(&self) -> usize {
        self.stops - usize::from(self.trailing_stop)
    }

    /// Residues per letter that actually occur, as `(letter, count)`, in
    /// descending count then alphabetical order.
    pub fn composition(&self) -> Vec<(u8, usize)> {
        let mut v: Vec<(u8, usize)> = self
            .counts
            .iter()
            .enumerate()
            .filter(|(_, &c)| c > 0)
            .map(|(i, &c)| (b'A' + i as u8, c))
            .collect();
        v.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
        v
    }
}

/// Residues whose letter is not one of the 22 with a measured mass.
fn unknown_count(counts: &[usize; 26]) -> usize {
    counts
        .iter()
        .enumerate()
        .filter(|(i, _)| tables::RESIDUE_AVERAGE[*i] == 0.0)
        .map(|(_, &c)| c)
        .sum()
}

/// Guruprasad, Reddy & Pandit (1990) instability index.
///
/// Walks the chain in order, because the index is a sum over *adjacent* pairs
/// and therefore the one quantity here that a letter-count cannot produce.
/// `None` unless every residue is one of the twenty the survey measured, and
/// the chain is long enough to have a pair at all.
fn instability_index(residues: &[u8], length: usize, counts: &[usize; 26]) -> Option<f64> {
    if length < 2 {
        return None;
    }
    // Any letter outside the twenty disqualifies the whole chain: DIWV has no
    // row for it and a zero row reads as "stabilising".
    for (i, &c) in counts.iter().enumerate() {
        if c > 0 && tables::HYDROPATHY[i] == 0.0 {
            return None;
        }
    }
    let mut sum = 0.0;
    let mut prev: Option<usize> = None;
    for &b in residues {
        let Some(i) = idx(b) else { continue };
        if let Some(p) = prev {
            sum += tables::DIWV[p][i];
        }
        prev = Some(i);
    }
    Some(10.0 / length as f64 * sum)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn stats(s: &str) -> ProteinStats {
        ProteinStats::of(s.as_bytes())
    }

    /// The one DIWV entry in four hundred that carries a third decimal.
    ///
    /// `tools/gen-protein-tables.py` emitted this table with two decimal places
    /// until 2026-12-16, which rounded 33.601 to 33.60. That is 0.001 per `FY`
    /// dipeptide: invisible on a single pair, and a disagreement with Biopython
    /// on ten of the 136 chains in `xcheck_seqstat.py` -- every one of them
    /// aromatic-rich, which is exactly the set a hand-picked vector would have
    /// missed. The generator now emits round-trip precision; this is the guard
    /// that notices if it ever stops.
    #[test]
    fn the_table_keeps_the_precision_it_was_generated_with() {
        let f = (b'F' - b'A') as usize;
        let y = (b'Y' - b'A') as usize;
        assert_eq!(
            tables::DIWV[f][y],
            33.601,
            "FY is the entry that catches a truncated regeneration"
        );
    }

    /// The loop that computes GRAVY treats a zero in the hydropathy table as
    /// "not measured". That is only sound while no measured residue is zero.
    #[test]
    fn no_residue_has_zero_hydropathy() {
        for c in b'A'..=b'Z' {
            let i = (c - b'A') as usize;
            if tables::RESIDUE_AVERAGE[i] != 0.0 && c != b'O' && c != b'U' {
                assert_ne!(
                    tables::HYDROPATHY[i],
                    0.0,
                    "{} is one of the twenty and must carry a hydropathy",
                    c as char
                );
            }
        }
    }

    #[test]
    fn an_empty_chain_reports_nothing_rather_than_zero() {
        let p = stats("");
        assert_eq!(p.length, 0);
        assert!(p.gravy.is_none());
        assert!(p.pi.is_none());
        assert!(p.instability.is_none());
        assert!(p.aliphatic_index.is_none());
        // No chain, so not even a water.
        assert_eq!(p.average.daltons, 0.0);
    }

    /// A single glycine is one residue plus one water, and nothing else.
    #[test]
    fn one_residue_is_itself_plus_a_water() {
        let p = stats("G");
        assert_eq!(p.length, 1);
        assert!((p.average.daltons - (57.0513 + 18.0153)).abs() < 1e-6);
        assert!(p.average.complete());
        // Two residues are needed for a dipeptide weight.
        assert!(p.instability.is_none());
    }

    #[test]
    fn an_unknown_residue_makes_the_mass_a_lower_bound_and_says_so() {
        let p = stats("GXG");
        assert_eq!(p.length, 3);
        assert_eq!(p.unknown, 1);
        assert!(!p.average.complete());
        assert_eq!(p.average.unweighed, 1);
        // The two glycines and a water are all that is in the number.
        assert!((p.average.daltons - (2.0 * 57.0513 + 18.0153)).abs() < 1e-6);
        // And the instability index refuses rather than reading X as zero.
        assert!(p.instability.is_none());
    }

    /// Selenocysteine has a mass but no hydropathy, so one number is available
    /// and the other is not. This asymmetry is the tables', not a bug.
    #[test]
    fn selenocysteine_weighs_but_has_no_hydropathy() {
        let p = stats("GUG");
        assert_eq!(p.unknown, 0, "U is one of the 22 that carry a mass");
        assert!(p.average.complete());
        let g = p.gravy.expect("the two glycines still have hydropathy");
        assert_eq!(g.n, 2, "averaged over the glycines only");
        assert!(p.instability.is_none(), "DIWV has no row for U");
    }

    #[test]
    fn stops_are_counted_and_not_weighed() {
        let p = stats("GG*GG");
        assert_eq!(p.stops, 1);
        assert_eq!(p.length, 4);
        assert!(p.average.complete());
    }

    /// A CDS ending in a stop is a CDS written correctly, and must not be
    /// reported as having an internal stop.
    ///
    /// Found by looking at real output: the editor drew "14 internal stop(s)"
    /// for a feature whose reading genuinely has fourteen, which was right --
    /// and would have drawn "1 internal stop(s)" for every correctly annotated
    /// CDS in existence, which is not.
    #[test]
    fn a_trailing_stop_is_not_an_internal_one() {
        let good = stats("MKVG*");
        assert_eq!(good.stops, 1);
        assert!(good.trailing_stop);
        assert_eq!(good.internal_stops(), 0, "this is a well-formed CDS");

        let broken = stats("MK*VG");
        assert_eq!(broken.stops, 1);
        assert!(!broken.trailing_stop);
        assert_eq!(broken.internal_stops(), 1);

        let both = stats("MK*VG*");
        assert_eq!(both.stops, 2);
        assert!(both.trailing_stop);
        assert_eq!(both.internal_stops(), 1);

        let none = stats("MKVG");
        assert!(!none.trailing_stop);
        assert_eq!(none.internal_stops(), 0);
    }

    /// Trailing whitespace must not hide the stop it follows -- a FASTA block
    /// ends in a newline and the reading is still complete.
    #[test]
    fn whitespace_after_a_stop_does_not_hide_it() {
        assert!(stats("MKVG*\n").trailing_stop);
        assert!(stats("MKVG*   ").trailing_stop);
    }

    #[test]
    fn whitespace_and_fasta_wrapping_are_ignored() {
        assert_eq!(stats("GG\nGG\r\n").average, stats("GGGG").average);
        assert_eq!(stats("  G G  ").length, 2);
    }

    #[test]
    fn lowercase_is_the_same_protein() {
        assert_eq!(stats("acdefghiklmnpqrstvwy"), stats("ACDEFGHIKLMNPQRSTVWY"));
    }

    /// Only W, Y and cystine absorb at 280 nm.
    #[test]
    fn extinction_counts_three_things_and_pairs_the_cysteines() {
        let p = stats("WWYCCC");
        assert_eq!(
            (p.extinction.trp, p.extinction.tyr, p.extinction.cys),
            (2, 1, 3)
        );
        assert_eq!(p.extinction.reduced, 2.0 * 5500.0 + 1490.0);
        // Three cysteines make one cystine, not one and a half.
        assert_eq!(p.extinction.cystine, 2.0 * 5500.0 + 1490.0 + 125.0);
    }

    /// A protein with no aromatics cannot be quantified at 280 nm, and the
    /// answer must not be a zero somebody divides an absorbance by.
    #[test]
    fn a_protein_that_does_not_absorb_has_no_a280() {
        let p = stats("GGGGAAAA");
        assert_eq!(p.extinction.reduced, 0.0);
        assert!(p.extinction.a280(&p.average, false).is_none());
    }

    #[test]
    fn a280_is_epsilon_over_mass() {
        let p = stats("WY");
        let a = p.extinction.a280(&p.average, false).expect("has aromatics");
        assert!((a - (5500.0 + 1490.0) / p.average.daltons).abs() < 1e-12);
    }

    /// Bisection cannot report a pI outside the interval it searches, so for a
    /// chain that titrates below it the answer is the edge and must say so.
    #[test]
    fn a_peptide_below_the_search_floor_is_flagged_not_fabricated() {
        let p = stats("DDDDDDDDDD").pi.expect("has residues");
        assert!(p.at_bound, "poly-aspartate titrates below pH {PI_MIN}");
        assert!((p.ph - PI_MIN).abs() < 0.01);

        let r = stats("RRRRRRRRRR").pi.expect("has residues");
        assert!(r.at_bound, "poly-arginine titrates above pH {PI_MAX}");
    }

    #[test]
    fn an_ordinary_protein_has_a_pi_inside_the_interval() {
        let p = stats("MKVLATGIVSRWEDQ").pi.expect("has residues");
        assert!(!p.at_bound);
        assert!(p.ph > PI_MIN && p.ph < PI_MAX);
        // And it is a root: the charge there is zero to within the step.
        let c = charge_at_ph(
            &stats("MKVLATGIVSRWEDQ").counts,
            Some(b'M'),
            Some(b'Q'),
            p.ph,
        );
        assert!(c.abs() < 0.01, "charge at the reported pI was {c}");
    }

    /// Biopython's own docstring example, which pins the whole charge model --
    /// the pKs, the terminal overrides and the bisection together.
    #[test]
    fn matches_biopythons_documented_examples() {
        assert!((stats("INGAR").pi.unwrap().ph - 9.75).abs() < 0.005);
        assert!((stats("PETER").pi.unwrap().ph - 4.53).abs() < 0.005);
        let charge = charge_at_ph(&stats("INGAR").counts, Some(b'I'), Some(b'R'), 7.0);
        assert!((charge - 0.76).abs() < 0.005, "charge at pH 7 was {charge}");
    }

    /// The instability index is a sum over adjacent pairs, so a chain's letter
    /// counts cannot produce it.
    ///
    /// # The premise is established here rather than assumed
    ///
    /// The obvious pair to test with is `AAAKKK` against `AKAKAK`, and it
    /// proves nothing: DIWV weights `AA`, `AK`, `KA` and `KK` all at 1.00, so
    /// those two chains have the same index whatever the implementation does,
    /// and a version that ignored order entirely would pass. Biopython returns
    /// 8.3333 for both, and so does this.
    ///
    /// `AW` is 1.00 and `WA` is −14.03, so tryptophan is where order shows.
    /// The asymmetry is asserted first: if a regenerated table ever made DIWV
    /// symmetric, this test would otherwise go quietly vacuous.
    #[test]
    fn instability_depends_on_order_not_just_composition() {
        let w = (b'W' - b'A') as usize;
        let a = (b'A' - b'A') as usize;
        assert_ne!(
            tables::DIWV[w][a],
            tables::DIWV[a][w],
            "the premise: this pair must be order-sensitive in the table"
        );

        let clustered = stats("AAAWWW").instability.unwrap();
        let alternating = stats("AWAWAW").instability.unwrap();
        assert_ne!(clustered, alternating, "a letter-count cannot produce this");
        assert!(
            alternating < clustered,
            "three WA steps at -14.03 each must pull it down: {alternating} vs {clustered}"
        );
    }

    #[test]
    fn aliphatic_index_weights_the_four_it_is_made_of() {
        // All alanine: 100% A and nothing else, so the index is 100.
        assert!((stats("AAAA").aliphatic_index.unwrap() - 100.0).abs() < 1e-9);
        // All isoleucine: 3.9 * 100.
        assert!((stats("IIII").aliphatic_index.unwrap() - 390.0).abs() < 1e-9);
        // Glycine is not aliphatic by this definition.
        assert!((stats("GGGG").aliphatic_index.unwrap() - 0.0).abs() < 1e-9);
    }

    #[test]
    fn composition_is_ordered_by_count_then_letter() {
        let p = stats("AAABBC");
        // B has no mass, but it is still a letter that occurred.
        assert_eq!(p.composition(), vec![(b'A', 3), (b'B', 2), (b'C', 1)]);
    }

    /// `idx` is the only thing between a hostile byte and an array index.
    #[test]
    fn bytes_outside_the_alphabet_cannot_reach_the_tables() {
        for b in 0u8..=255 {
            if let Some(i) = idx(b) {
                assert!(i < 26, "byte {b} mapped to index {i}");
            }
        }
        // Digits, punctuation and high bytes are simply not residues.
        let p = ProteinStats::of(b"G1G-G\xffG");
        assert_eq!(p.length, 4);
    }
}
