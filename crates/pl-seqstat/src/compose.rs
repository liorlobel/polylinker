//! What a nucleotide sequence is made of.
//!
//! Base counts, GC content, third-position GC, and GC skew. All of it is
//! counting; the care is entirely in the denominators.

/// What a sequence is made of, by letter.
///
/// # There is another `Composition`, and this is not a fork of it
///
/// [`pl_core::iupac::Composition`] counts `a`, `c`, `g`, `t` and `other`, and
/// its `gc_percent` **already divides by the unambiguous bases** rather than by
/// the length -- so the defect this module's header warns about is one the rest
/// of this tree does not have. The two must therefore agree, and
/// `agrees_with_pl_core_on_gc` holds them to it over generated sequences.
///
/// This one exists because three things here need more than five counters:
/// [`gc3`] needs per-letter counts at third positions, the report needs to tell
/// an `N` (a base whose identity is unknown) from an `X` (not a base at all),
/// which `other` lumps together, and [`Gc`] carries the denominator with it so
/// that a caller cannot print the fraction alone.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Composition {
    /// Letters examined. Whitespace, digits and punctuation are not letters.
    pub length: u64,
    /// Count per letter, indexed by `letter - b'A'`.
    pub counts: [u64; 26],
    /// `A`, `C`, `G`, `T` and `U` -- the bases whose identity is known.
    pub unambiguous: u64,
    /// The other IUPAC nucleotide codes: `N`, `R`, `Y`, `S`, `W`, `K`, `M`,
    /// `B`, `D`, `H`, `V`.
    pub ambiguous: u64,
    /// Letters that are not nucleotide codes at all.
    pub other: u64,
}

/// A GC fraction, with both of the numbers it was computed from.
///
/// # Why this is not an `f64`
///
/// Because `(G+C)/length` is wrong on any sequence with an `N` in it, in a way
/// that looks right. The `N`s land in the denominator and never in the
/// numerator, so masking a repeat *lowers* the reported GC of a sequence nobody
/// edited, and a heavily masked draft genome reads as AT-rich when it is not.
///
/// `fraction` is therefore over [`Gc::over`] -- the bases whose identity is
/// known -- and [`Gc::excluded`] is what it refused to guess at. A caller that
/// wants the naive number can compute it; a caller that prints `fraction`
/// without printing `excluded` is making a claim it cannot support, and having
/// both here is what makes that visible at the call site.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Gc {
    /// G+C over the bases that have an identity, in `0.0..=1.0`.
    pub fraction: f64,
    /// Bases the fraction is over.
    pub over: u64,
    /// Bases left out because their identity is not known.
    pub excluded: u64,
}

impl Gc {
    /// The fraction as a percentage.
    pub fn percent(&self) -> f64 {
        self.fraction * 100.0
    }
}

#[inline]
fn idx(b: u8) -> Option<usize> {
    let up = b.to_ascii_uppercase();
    if up.is_ascii_uppercase() {
        Some((up - b'A') as usize)
    } else {
        None
    }
}

/// `true` for the five letters whose base identity is known.
///
/// `U` counts: an RNA sequence is not an unknown sequence, and uracil pairs
/// with adenine exactly as thymine does for every purpose on this page.
#[inline]
fn is_unambiguous(i: usize) -> bool {
    matches!(i, 0 | 2 | 6 | 19 | 20) // A C G T U
}

/// `true` for an IUPAC code that stands for more than one base.
#[inline]
fn is_ambiguous(i: usize) -> bool {
    // N R Y S W K M B D H V
    matches!(i, 13 | 17 | 24 | 18 | 22 | 10 | 12 | 1 | 3 | 7 | 21)
}

impl Composition {
    /// Count `seq`.
    pub fn of(seq: &[u8]) -> Self {
        let mut counts = [0u64; 26];
        let (mut length, mut unambiguous, mut ambiguous, mut other) = (0, 0, 0, 0);
        for &b in seq {
            let Some(i) = idx(b) else { continue };
            counts[i] += 1;
            length += 1;
            if is_unambiguous(i) {
                unambiguous += 1;
            } else if is_ambiguous(i) {
                ambiguous += 1;
            } else {
                other += 1;
            }
        }
        Self {
            length,
            counts,
            unambiguous,
            ambiguous,
            other,
        }
    }

    /// Count of one base, case-insensitively.
    pub fn count(&self, base: u8) -> u64 {
        idx(base).map(|i| self.counts[i]).unwrap_or(0)
    }

    /// GC content over the bases whose identity is known.
    ///
    /// `None` when there are none -- a sequence of nothing but `N` has no GC
    /// content, and `0.0` would say it was AT-rich.
    pub fn gc(&self) -> Option<Gc> {
        if self.unambiguous == 0 {
            return None;
        }
        let gc = self.count(b'G') + self.count(b'C');
        Some(Gc {
            fraction: gc as f64 / self.unambiguous as f64,
            over: self.unambiguous,
            excluded: self.length - self.unambiguous,
        })
    }
}

/// GC at the third position of each codon, which is where synonymous choice
/// lives.
///
/// Given a coding sequence in frame, this is the composition signal that codon
/// choice can move without changing one residue -- so it, and not whole-sequence
/// GC, is what a host's codon bias shows up in.
///
/// `whole_codons_only` decides what happens to a trailing partial codon. `true`
/// drops it, which is what a reader wants from a CDS whose length is not a
/// multiple of three because the annotation is slightly off. `false` refuses
/// such a sequence outright with `None`, which is what a caller that has
/// promised its input is a real CDS should ask for.
pub fn gc3(cds: &[u8], whole_codons_only: bool) -> Option<Gc> {
    let bases: Vec<u8> = cds.iter().copied().filter(|b| idx(*b).is_some()).collect();
    if !whole_codons_only && !bases.len().is_multiple_of(3) {
        return None;
    }
    let codons = bases.len() / 3;
    if codons == 0 {
        return None;
    }
    let mut third = [0u64; 26];
    for c in 0..codons {
        if let Some(i) = idx(bases[c * 3 + 2]) {
            third[i] += 1;
        }
    }
    let known: u64 = (0..26)
        .filter(|&i| is_unambiguous(i))
        .map(|i| third[i])
        .sum();
    if known == 0 {
        return None;
    }
    let gc = third[(b'G' - b'A') as usize] + third[(b'C' - b'A') as usize];
    Some(Gc {
        fraction: gc as f64 / known as f64,
        over: known,
        excluded: codons as u64 - known,
    })
}

/// One window of the GC skew walk.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SkewWindow {
    /// 0-based offset of the window's first base.
    pub start: u64,
    /// `(G − C) / (G + C)` over the window, or `None` where the window holds no
    /// G and no C and the ratio is `0/0`.
    pub skew: Option<f64>,
    /// Running sum of the defined skews up to and including this window.
    ///
    /// The cumulative curve is the useful one: on a bacterial chromosome its
    /// minimum sits at the replication origin and its maximum at the terminus,
    /// because leading and lagging strands mutate differently. On a plasmid it
    /// shows the same asymmetry wherever replication is unidirectional, and
    /// nothing at all where it is not -- a flat curve is a real answer.
    pub cumulative: f64,
}

/// Walk `seq` in windows and report GC skew in each.
///
/// `step` may be smaller than `window` for an overlapping walk. On a circular
/// molecule the last windows wrap through the origin, because a plasmid has no
/// end for a window to fall off and stopping short would leave the join -- often
/// the interesting part -- unexamined.
///
/// Returns an empty vector if `window` or `step` is zero, or if the sequence is
/// shorter than one window on a linear molecule.
pub fn skew(seq: &[u8], window: usize, step: usize, circular: bool) -> Vec<SkewWindow> {
    if window == 0 || step == 0 {
        return Vec::new();
    }
    let bases: Vec<u8> = seq
        .iter()
        .filter_map(|b| idx(*b).map(|_| b.to_ascii_uppercase()))
        .collect();
    let n = bases.len();
    if n == 0 || (!circular && n < window) {
        return Vec::new();
    }

    let last_start = if circular { n } else { n - window + 1 };
    let mut out = Vec::new();
    let mut cumulative = 0.0;
    let mut start = 0usize;
    while start < last_start {
        let (mut g, mut c) = (0u64, 0u64);
        for k in 0..window {
            let i = start + k;
            let i = if i < n {
                i
            } else if circular {
                i - n
            } else {
                break;
            };
            match bases[i] {
                b'G' => g += 1,
                b'C' => c += 1,
                _ => {}
            }
        }
        let skew = if g + c == 0 {
            None
        } else {
            Some((g as f64 - c as f64) / (g + c) as f64)
        };
        if let Some(s) = skew {
            cumulative += s;
        }
        out.push(SkewWindow {
            start: start as u64,
            skew,
            cumulative,
        });
        start += step;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_what_is_there_and_classifies_it() {
        let c = Composition::of(b"ACGTNRX");
        assert_eq!(c.length, 7);
        assert_eq!(c.unambiguous, 4);
        assert_eq!(c.ambiguous, 2, "N and R");
        assert_eq!(c.other, 1, "X is not a nucleotide code");
    }

    #[test]
    fn whitespace_and_numbers_are_not_bases() {
        // The shape of a GenBank ORIGIN block, pasted whole.
        let c = Composition::of(b"   1 acgtac gtacgt\n  61 ggcc\n");
        assert_eq!(c.length, 16);
        assert_eq!(c.unambiguous, 16);
    }

    #[test]
    fn rna_is_not_an_unknown_sequence() {
        let c = Composition::of(b"ACGU");
        assert_eq!(c.unambiguous, 4);
        assert_eq!(c.gc().unwrap().fraction, 0.5);
    }

    /// The defect this module exists to avoid.
    #[test]
    fn masking_a_region_does_not_change_the_reported_gc() {
        let plain = Composition::of(b"GCGCATAT").gc().unwrap();
        let masked = Composition::of(b"GCGCNNNN").gc().unwrap();
        assert_eq!(plain.fraction, 0.5);
        assert_eq!(
            masked.fraction, 1.0,
            "the four known bases are all G or C; the Ns are not evidence of AT"
        );
        assert_eq!(masked.over, 4);
        assert_eq!(masked.excluded, 4);
        // And the naive number, which this refuses to report, would be 0.5 --
        // identical to the unmasked sequence and wrong about both.
    }

    /// Two types counting the same thing must not drift apart.
    ///
    /// `pl_core::iupac::Composition::gc_percent` divides by the unambiguous
    /// bases exactly as this does. Nothing but a test keeps that true: the two
    /// live in different crates, and a change to either that "fixed" the
    /// denominator would be invisible from the other side.
    #[test]
    fn agrees_with_pl_core_on_gc() {
        // Deterministic, and biased at the shapes where a denominator shows:
        // all-known, all-unknown, masked, and mixed.
        let cases: Vec<Vec<u8>> = vec![
            b"".to_vec(),
            b"A".to_vec(),
            b"GCGCATAT".to_vec(),
            b"GCGCNNNN".to_vec(),
            b"NNNN".to_vec(),
            b"ACGURYKMBVDHSWN".to_vec(),
            b"acgtACGT".to_vec(),
            b"XXXX".to_vec(),
            b"ACGTXXXXNNNN".to_vec(),
        ];
        for seq in cases {
            let mine = Composition::of(&seq).gc();
            let theirs = pl_core::iupac::Composition::of(&seq).gc_percent();
            match (mine, theirs) {
                (Some(a), Some(b)) => assert!(
                    (a.percent() - b).abs() < 1e-12,
                    "{:?}: {} vs {}",
                    String::from_utf8_lossy(&seq),
                    a.percent(),
                    b
                ),
                (None, None) => {}
                (m, t) => panic!(
                    "{:?}: one refused and the other did not -- {m:?} vs {t:?}",
                    String::from_utf8_lossy(&seq)
                ),
            }
        }
    }

    #[test]
    fn a_sequence_of_nothing_but_n_has_no_gc_content() {
        assert!(Composition::of(b"NNNN").gc().is_none());
        assert!(Composition::of(b"").gc().is_none());
    }

    #[test]
    fn gc3_reads_only_third_positions() {
        // Third bases are G, G, G; the rest are A and T.
        let g = gc3(
            b"AAG ATG AAG"
                .iter()
                .filter(|b| **b != b' ')
                .copied()
                .collect::<Vec<_>>()
                .as_slice(),
            false,
        )
        .unwrap();
        assert_eq!(g.fraction, 1.0);
        assert_eq!(g.over, 3);
    }

    #[test]
    fn gc3_can_refuse_a_sequence_that_is_not_whole_codons() {
        assert!(gc3(b"AAGATGAA", false).is_none(), "8 bases is not codons");
        let dropped = gc3(b"AAGATGAA", true).expect("drops the partial codon");
        assert_eq!(dropped.over, 2, "two whole codons, two third positions");
    }

    #[test]
    fn skew_is_none_where_there_is_no_g_and_no_c() {
        let w = skew(b"AAAATTTT", 4, 4, false);
        assert_eq!(w.len(), 2);
        assert!(w.iter().all(|x| x.skew.is_none()), "0/0 is not 0");
        assert_eq!(w[1].cumulative, 0.0, "undefined windows add nothing");
    }

    #[test]
    fn skew_sign_follows_g_minus_c() {
        let g = skew(b"GGGG", 4, 4, false);
        assert_eq!(g[0].skew, Some(1.0));
        let c = skew(b"CCCC", 4, 4, false);
        assert_eq!(c[0].skew, Some(-1.0));
        let even = skew(b"GCGC", 4, 4, false);
        assert_eq!(even[0].skew, Some(0.0));
    }

    #[test]
    fn cumulative_skew_accumulates() {
        let w = skew(b"GGGGCCCC", 4, 4, false);
        assert_eq!(w[0].cumulative, 1.0);
        assert_eq!(w[1].cumulative, 0.0, "+1 then -1");
    }

    /// A plasmid has no end, so the walk must not stop a window short of the
    /// origin and leave the join unexamined.
    #[test]
    fn a_circular_walk_wraps_through_the_origin() {
        let linear = skew(b"GGGGCCCC", 4, 1, false);
        let circular = skew(b"GGGGCCCC", 4, 1, true);
        assert_eq!(linear.len(), 5, "windows that fit entirely inside");
        assert_eq!(circular.len(), 8, "one per base, wrapping");
        // The wrapped window starting at 6 is CC|GG, which is even.
        assert_eq!(circular[6].skew, Some(0.0));
    }

    #[test]
    fn degenerate_windows_are_refused_rather_than_guessed() {
        assert!(skew(b"ACGT", 0, 1, false).is_empty());
        assert!(skew(b"ACGT", 4, 0, false).is_empty());
        assert!(
            skew(b"ACG", 4, 1, false).is_empty(),
            "shorter than a window"
        );
        assert!(skew(b"", 4, 1, true).is_empty());
    }
}
