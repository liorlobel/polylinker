//! The context a start codon sits in.
//!
//! A ribosome does not find a start codon by looking for `ATG`. In eukaryotes
//! it scans from the cap and commits based on the bases immediately around the
//! first `AUG` it meets; in bacteria it is positioned by a purine-rich stretch
//! upstream that pairs with the 3' end of the 16S rRNA. Both mechanisms are
//! sequence-visible, which is why a construct that expresses badly often has
//! nothing wrong with its coding sequence at all.
//!
//! # What this reports, and what it refuses to
//!
//! **The context, and a classification of it. Not a rate.**
//!
//! There is a strong temptation to emit a number -- "initiation score 0.78" --
//! and it would be dishonest. The measured relationship between either motif and
//! actual protein yield is real but weak and strain-, transcript- and
//! growth-condition-dependent: published Shine-Dalgarno strength explains a
//! minority of the variance in expression, and the rest is mRNA folding,
//! codon usage, and effects nobody has a sequence model for. A number implies a
//! precision that does not exist.
//!
//! So: the bases are extracted, the diagnostic positions are named, and the
//! classification is the coarse one the original papers support. What it is
//! good for is catching the construct where the context is plainly wrong --
//! a pyrimidine at −3 with no `G` at +4, or no purine-rich stretch anywhere in
//! the 20 bases before the start.

/// How well a eukaryotic start codon's context matches Kozak's consensus.
///
/// Kozak (1986, 1987) established by mutagenesis that two positions dominate:
/// a purine at **−3** and a `G` at **+4**, counting the `A` of `AUG` as +1 and
/// with no zero. The rest of the `gccRccAUGG` consensus contributes much less.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KozakStrength {
    /// Purine at −3 **and** `G` at +4.
    Strong,
    /// One of the two, not both. Kozak's own term for this is "adequate".
    Adequate,
    /// Neither. Scanning ribosomes leak past these.
    Weak,
}

/// The bases around a eukaryotic start codon.
#[derive(Debug, Clone, PartialEq)]
pub struct Kozak {
    /// The base at −3, or `None` when the start is too close to the 5' end for
    /// there to be one.
    ///
    /// `None` is not "weak": a start codon three bases from the end of the
    /// sequence you were given has an unknown context, not a bad one. The
    /// commonest cause is a CDS annotated from the start of its own record,
    /// where the real 5' UTR is simply not in the file.
    pub minus_three: Option<u8>,
    /// The base at +4, immediately after the start codon.
    pub plus_four: Option<u8>,
    /// −6 to +4 inclusive where available, as given.
    pub context: Vec<u8>,
    pub strength: Option<KozakStrength>,
}

#[inline]
fn is_purine(b: u8) -> bool {
    matches!(b.to_ascii_uppercase(), b'A' | b'G')
}

/// Read the Kozak context of the start codon at `start` (0-based).
///
/// Returns `None` if `start` is not within `seq`.
pub fn kozak(seq: &[u8], start: usize) -> Option<Kozak> {
    if start >= seq.len() {
        return None;
    }
    let up = |i: usize| seq.get(i).map(|b| b.to_ascii_uppercase());
    let minus_three = start.checked_sub(3).and_then(up);
    let plus_four = up(start + 3);

    let from = start.saturating_sub(6);
    let to = (start + 4).min(seq.len());
    let context: Vec<u8> = seq[from..to]
        .iter()
        .map(|b| b.to_ascii_uppercase())
        .collect();

    // Classify only when both diagnostic positions are present. Guessing from
    // one of them would report "adequate" for every truncated record.
    let strength = match (minus_three, plus_four) {
        (Some(m), Some(p)) => Some(match (is_purine(m), p == b'G') {
            (true, true) => KozakStrength::Strong,
            (false, false) => KozakStrength::Weak,
            _ => KozakStrength::Adequate,
        }),
        _ => None,
    };

    Some(Kozak {
        minus_three,
        plus_four,
        context,
        strength,
    })
}

/// The canonical Shine-Dalgarno sequence, as it appears in the mRNA.
///
/// This is the stretch that pairs with the 3' end of the 16S rRNA
/// (`...GAUCACCUCCUUA-3'` in *E. coli*); `AGGAGG` is its perfect complement and
/// the motif every textbook quotes. Real ribosome binding sites are partial
/// matches to it, which is why the search below scores complementarity rather
/// than looking for this string.
pub const SHINE_DALGARNO: &[u8] = b"AGGAGG";

/// A candidate ribosome binding site upstream of a start codon.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Rbs {
    /// 0-based start of the best-matching stretch.
    pub at: u64,
    /// How many of the six positions match `AGGAGG`.
    pub matches: u8,
    /// Bases between the end of the match and the start codon.
    ///
    /// *E. coli* initiates best at roughly 5 to 9. Too short and the ribosome
    /// cannot reach; too long and the positioning is lost. This is the number
    /// that is wrong far more often than the motif itself, because a motif
    /// pasted in from another construct brings its own spacing.
    pub spacing: u64,
}

/// The best Shine-Dalgarno-like stretch in the `window` bases before `start`.
///
/// Returns `None` when there is no upstream sequence to search, which -- as
/// with [`kozak`] -- means "not in the file", not "absent from the construct".
///
/// Only the best match is returned. A ribosome binds one site, and listing
/// every 3-of-6 match in a 20 base window would bury it: an `AGG` occurs by
/// chance every 64 bases.
pub fn shine_dalgarno(seq: &[u8], start: usize, window: usize) -> Option<Rbs> {
    let n = SHINE_DALGARNO.len();
    if start < n || window < n {
        return None;
    }
    let from = start.saturating_sub(window);
    let to = start.checked_sub(n)?;
    if from > to {
        return None;
    }
    let mut best: Option<Rbs> = None;
    for i in from..=to {
        let w = &seq[i..i + n];
        let matches = w
            .iter()
            .zip(SHINE_DALGARNO)
            .filter(|(a, b)| a.to_ascii_uppercase() == **b)
            .count() as u8;
        let cand = Rbs {
            at: i as u64,
            matches,
            spacing: (start - (i + n)) as u64,
        };
        // More matches wins; on a tie, the one closer to the canonical spacing,
        // because two equally good motifs are distinguished by position alone.
        let better = match &best {
            None => true,
            Some(b) => {
                let d = |s: u64| if s < 5 { 5 - s } else { s.saturating_sub(9) };
                (cand.matches, d(b.spacing)) > (b.matches, d(cand.spacing))
            }
        };
        if better {
            best = Some(cand);
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_perfect_kozak_context_is_strong() {
        //                     -6    -3   +1    +4
        let k = kozak(b"GCCGCCACCATGGTT", 9).unwrap();
        assert_eq!(k.minus_three, Some(b'A'), "purine at -3");
        assert_eq!(k.plus_four, Some(b'G'));
        assert_eq!(k.strength, Some(KozakStrength::Strong));
    }

    #[test]
    fn losing_either_diagnostic_position_makes_it_adequate() {
        // Pyrimidine at -3, G at +4.
        let a = kozak(b"GCCGCCTCCATGGTT", 9).unwrap();
        assert_eq!(a.strength, Some(KozakStrength::Adequate));
        // Purine at -3, no G at +4.
        let b = kozak(b"GCCGCCACCATGTTT", 9).unwrap();
        assert_eq!(b.strength, Some(KozakStrength::Adequate));
    }

    #[test]
    fn losing_both_makes_it_weak() {
        let k = kozak(b"GCCGCCTCCATGTTT", 9).unwrap();
        assert_eq!(k.strength, Some(KozakStrength::Weak));
    }

    /// A start codon near the 5' end of the record has an UNKNOWN context, and
    /// calling that "weak" would mislabel every CDS annotated from base 1.
    #[test]
    fn a_truncated_context_is_unknown_rather_than_weak() {
        let k = kozak(b"ATGGTT", 0).unwrap();
        assert_eq!(k.minus_three, None);
        assert_eq!(k.strength, None, "no -3 base means no classification");
        // The +4 base is still reported, because it is still there.
        assert_eq!(k.plus_four, Some(b'G'));
    }

    #[test]
    fn a_start_past_the_end_has_no_context_at_all() {
        assert!(kozak(b"ACGT", 9).is_none());
    }

    #[test]
    fn lowercase_is_read_the_same_way() {
        assert_eq!(
            kozak(b"gccgccaccatggtt", 9).unwrap().strength,
            Some(KozakStrength::Strong)
        );
    }

    #[test]
    fn a_canonical_rbs_is_found_with_its_spacing() {
        // AGGAGG, then 7 bases, then ATG.
        let seq = b"TTTTAGGAGGTTTTTTTATGAAA";
        let r = shine_dalgarno(seq, 17, 20).unwrap();
        assert_eq!(r.matches, 6, "a perfect match to AGGAGG");
        assert_eq!(r.at, 4);
        assert_eq!(
            r.spacing, 7,
            "between the end of the motif and the A of ATG"
        );
    }

    #[test]
    fn the_best_match_wins_not_the_first() {
        // A weak AGG early, a perfect AGGAGG later.
        let seq = b"AGGTTTTTTTAGGAGGTTTTTTTATGAAA";
        let r = shine_dalgarno(seq, 23, 24).unwrap();
        assert_eq!(r.matches, 6);
        assert_eq!(r.at, 10);
    }

    /// Two equally good motifs are told apart by spacing alone.
    #[test]
    fn a_tie_is_broken_towards_the_workable_spacing() {
        // AGGAGG twice: once far too close, once in range.
        let mut seq = Vec::new();
        seq.extend_from_slice(b"AGGAGG"); // at 0, spacing 20
        seq.extend_from_slice(b"TTTTTTTTTTTTTT"); // 14
        seq.extend_from_slice(b"AGGAGG"); // at 20, spacing 0
        seq.extend_from_slice(b"ATGAAA");
        let r = shine_dalgarno(&seq, 26, 30).unwrap();
        assert_eq!(r.matches, 6);
        // Spacing 20 is further from 5..9 than 0 is, so the later one wins; the
        // assertion is that position, not order, decided it.
        assert_eq!(r.at, 20, "the one nearer a workable spacing");
    }

    #[test]
    fn no_upstream_sequence_means_unknown_not_absent() {
        assert!(shine_dalgarno(b"ATGAAA", 0, 20).is_none());
        assert!(
            shine_dalgarno(b"TTATGAAA", 2, 20).is_none(),
            "fewer than six"
        );
        assert!(
            shine_dalgarno(b"TTTTTTTTTTATGAAA", 10, 3).is_none(),
            "window too small"
        );
    }

    /// An AT-rich upstream region has no purine-rich stretch, and the report
    /// must be able to say so rather than always finding something.
    #[test]
    fn a_region_with_no_motif_scores_low_rather_than_failing() {
        let seq = b"TTTTTTTTTTTTTTTTTTTTATGAAA";
        let r = shine_dalgarno(seq, 20, 20).unwrap();
        assert!(r.matches <= 2, "no purine stretch here, got {}", r.matches);
    }
}
