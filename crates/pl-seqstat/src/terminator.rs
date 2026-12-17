//! Rho-independent transcription terminators.
//!
//! # What one is, and why a construct needs it
//!
//! A bacterial RNA polymerase stops at an **intrinsic terminator**: a GC-rich
//! hairpin in the transcript, immediately followed by a run of uracils. The
//! hairpin stalls the polymerase and the weak rU·dA hybrid behind it lets the
//! transcript go. Two parts, both required — a hairpin with no U-tail pauses
//! and then carries on, and a U-tail with no hairpin does nothing at all.
//!
//! It matters because transcription that does not stop runs into whatever is
//! downstream. In a plasmid that means antisense RNA across the next gene,
//! interference with the origin, and a construct that expresses less than its
//! promoter would suggest while nothing about the gene looks wrong.
//!
//! # What this reports, and what it refuses to
//!
//! **Geometry, and a score built only from the geometry.** Stem length, loop
//! length, how many of the tail's first bases are T, and the hairpin's GC
//! fraction. Nothing here predicts termination *efficiency*: that depends on
//! the hairpin's free energy, on the exact tail, and on the polymerase, and
//! published predictors disagree with one another and with experiment often
//! enough that a percentage would be an invention.
//!
//! So this answers "is there something terminator-shaped here, and what is it
//! made of". Whether it terminates is a question for the bench, and
//! `pl-design`'s `fold` is where free energy lives if a caller wants it.
//!
//! The terminators found are **on the strand as given**. A terminator for a
//! gene on the other strand is found by searching the reverse complement,
//! which the caller does, because this module has no opinion about which
//! strand a transcript is on.

/// A candidate intrinsic terminator.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Terminator {
    /// 0-based start of the first stem arm.
    pub start: u64,
    /// 0-based, exclusive, end of the U-tail.
    pub end: u64,
    /// Bases in one arm of the stem.
    pub stem: u64,
    /// Bases between the arms.
    pub loop_len: u64,
    /// `T` among the first [`TAIL_WINDOW`] bases after the hairpin.
    pub tail_t: u64,
    /// `G` or `C` in one arm of the stem, out of `stem`.
    pub stem_gc: u64,
    /// Positions in the stem whose bases do not pair.
    ///
    /// Reported rather than hidden: a stem with two mismatches is a weaker
    /// structure than one without, and a reader comparing two candidates needs
    /// to see the difference.
    pub stem_mismatch: u64,
}

impl Terminator {
    /// Where the hairpin ends and the tail begins, 0-based.
    pub fn tail_start(&self) -> u64 {
        self.start + self.stem * 2 + self.loop_len
    }

    /// Fraction of the stem that is G or C, in `0.0..=1.0`.
    pub fn stem_gc_fraction(&self) -> f64 {
        if self.stem == 0 {
            return 0.0;
        }
        self.stem_gc as f64 / self.stem as f64
    }

    /// A rough ranking, deliberately crude and deliberately not a probability.
    ///
    /// Longer stems, more GC in the stem and more T in the tail all make a
    /// terminator more convincing, so the score adds them. The weights are a
    /// reading order, not a model: a caller should sort by this and then look
    /// at the parts, which is why every part is a public field.
    pub fn score(&self) -> f64 {
        self.stem as f64 * self.stem_gc_fraction() + self.tail_t as f64 - self.stem_mismatch as f64
    }
}

/// How many bases after the hairpin are examined for the U-tail.
///
/// Eight, because the tail that matters is the one inside the transcription
/// bubble when the hairpin forms, and that is about this long. A longer window
/// would let a T-rich stretch far downstream stand in for a tail that is not
/// there.
pub const TAIL_WINDOW: u64 = 8;

/// What a candidate has to clear.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Criteria {
    /// Shortest stem arm to consider.
    pub min_stem: u64,
    /// Longest stem arm to consider.
    pub max_stem: u64,
    /// Shortest loop. Three is the physical floor for a nucleic-acid hairpin.
    pub min_loop: u64,
    pub max_loop: u64,
    /// `T` required among the first [`TAIL_WINDOW`] bases after the hairpin.
    pub min_tail_t: u64,
    /// Fraction of the stem that must be G or C.
    pub min_stem_gc: f64,
    /// Mismatched positions tolerated inside the stem.
    ///
    /// **Real terminator stems are not perfect**, and requiring them to be
    /// finds almost nothing. The T7 terminator that every pET vector carries
    /// has no perfect stem of even four base pairs anywhere in it; its hairpin
    /// needs two mismatches before it appears at all. A perfect-stem search is
    /// a search for textbook diagrams rather than for sequences.
    ///
    /// A stem never *ends* on a mismatch, however many are allowed: a
    /// non-pairing base at the tip of a stem is not part of the stem, and
    /// counting it would inflate every length reported here.
    pub max_mismatch: u64,
}

impl Default for Criteria {
    fn default() -> Self {
        Self {
            // A stem under 4 bp is not a hairpin anyone would believe, and
            // over 20 is a different structure.
            min_stem: 5,
            max_stem: 20,
            // Three is where a nucleic-acid loop physically stops closing.
            min_loop: 3,
            max_loop: 10,
            // Four T in eight: enough to be a tail, loose enough to find the
            // imperfect ones that are most of the real examples.
            min_tail_t: 4,
            // Loose, and loose on purpose. The point of a GC floor is to
            // exclude AT-rich hairpins, which do not stall a polymerase --
            // not to require the GC-richness of a textbook figure. The T7
            // terminator's own stem is 3 GC in 8, and a floor of 0.5 rejects
            // it; this is the number that admits a real terminator while
            // still excluding a stem that is mostly A and T.
            min_stem_gc: 0.35,
            max_mismatch: 2,
        }
    }
}

#[inline]
fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        other => other,
    }
}

#[inline]
fn pairs(a: u8, b: u8) -> bool {
    matches!(a, b'A' | b'C' | b'G' | b'T' | b'U') && complement(a) == b
}

/// Find candidate intrinsic terminators in `seq`, strongest first.
///
/// # How
///
/// For every position and every loop size, grow a stem outwards while the
/// bases pair, then look at the eight bases after the hairpin for a U-tail.
/// A candidate is kept only when the stem, the loop, the stem's GC and the
/// tail all clear [`Criteria`] — all four, because each one alone matches
/// something that is not a terminator.
///
/// Overlapping candidates that share a hairpin axis are collapsed to the
/// longest stem, for the reason [`crate::repeats`] collapses hairpins: one
/// structure reported eleven times at shrinking lengths reads as eleven
/// findings.
pub fn find(seq: &[u8], c: &Criteria) -> Vec<Terminator> {
    // U is read as T throughout. A terminator in an mRNA and the same
    // terminator in the DNA that encodes it are the same structure, and
    // complementing U separately only creates a strand where A pairs with T
    // but not with U.
    let bases: Vec<u8> = seq
        .iter()
        .filter(|b| b.is_ascii_alphabetic())
        .map(|b| match b.to_ascii_uppercase() {
            b'U' => b'T',
            other => other,
        })
        .collect();
    let n = bases.len() as u64;
    if n == 0 || c.min_stem == 0 {
        return Vec::new();
    }

    // Keyed by the loop, which is what identifies one hairpin: every stem
    // length that pairs around the same loop is the same structure seen at a
    // different extent, and reporting each of them is the cascade
    // `crate::repeats` had to collapse.
    let mut best: std::collections::HashMap<u64, Terminator> = std::collections::HashMap::new();

    // ANCHOR THE LOOP AND GROW OUTWARDS.
    //
    // The first version anchored `start` and grew inwards, which is wrong:
    // the loop's position depends on the final stem length, so the right-hand
    // index moved as the stem grew and the arms stopped lining up after the
    // first base. Growing outwards from a fixed loop keeps both arms in step.
    for loop_start in 0..n {
        for loop_len in c.min_loop..=c.max_loop {
            let after_loop = loop_start + loop_len;
            if after_loop >= n {
                break;
            }
            // EVERY STEM LENGTH, NOT JUST THE LONGEST ONE THAT PAIRS.
            //
            // Taking the maximal stem looks right and destroys the thing being
            // looked for: a terminator's stem is followed by a T-tail, the
            // sequence before its stem is often A-rich, and A pairs with T. So
            // a greedy walk runs straight out of the stem, through the A run
            // and into the tail -- and the candidate is then thrown away for
            // having no tail left. A real 5 bp stem followed by TTTT was
            // invisible for exactly this reason.
            //
            // So each length is scored with the tail it actually leaves, and
            // the best wins. That is also the more faithful reading: the
            // hairpin that forms is the one that works, not the longest one
            // the sequence could in principle pair.
            // Walk outwards once, recording the state at each length, so
            // every stem length can be scored without re-walking.
            //
            // A stem may pass through up to `max_mismatch` non-pairing
            // positions, because real terminator stems do; see
            // `Criteria::max_mismatch`. It may not END on one, so only lengths
            // whose last position paired are offered below.
            struct At {
                gc: u64,
                mismatch: u64,
                ends_paired: bool,
            }
            let mut at: Vec<At> = Vec::with_capacity(c.max_stem as usize);
            let mut gc = 0u64;
            let mut mismatch = 0u64;
            let mut reach = 0u64;
            while reach < c.max_stem {
                let Some(li) = loop_start.checked_sub(reach + 1) else {
                    break;
                };
                let ri = after_loop + reach;
                if ri >= n {
                    break;
                }
                let (a, b) = (bases[li as usize], bases[ri as usize]);
                let paired = pairs(a, b);
                if !paired {
                    mismatch += 1;
                    if mismatch > c.max_mismatch {
                        break;
                    }
                } else if matches!(a, b'G' | b'C') {
                    gc += 1;
                }
                reach += 1;
                at.push(At {
                    gc,
                    mismatch,
                    ends_paired: paired,
                });
            }
            if reach < c.min_stem {
                continue;
            }
            // THE INNERMOST PAIR MUST PAIR, at either end of the budget.
            //
            // A mismatch next to the loop is not a stem position at all: it
            // is a loop two bases larger with a stem one shorter, and that
            // structure is found on its own by the iteration over `loop_len`.
            // Allowing it here reports the same hairpin twice, once with an
            // honest loop and once with a mismatch standing in for it.
            if !at[0].ends_paired {
                continue;
            }

            let axis = 2 * loop_start + loop_len;
            for stem in c.min_stem..=reach {
                let state = &at[(stem - 1) as usize];
                // A stem that ends on a mismatch is not that long.
                if !state.ends_paired {
                    continue;
                }
                let stem_gc = state.gc;
                let hairpin_end = after_loop + stem;
                if hairpin_end >= n {
                    break;
                }
                let tail_end = (hairpin_end + TAIL_WINDOW).min(n);
                let tail_t = bases[hairpin_end as usize..tail_end as usize]
                    .iter()
                    .filter(|b| **b == b'T')
                    .count() as u64;
                if tail_t < c.min_tail_t {
                    continue;
                }
                let cand = Terminator {
                    start: loop_start - stem,
                    end: tail_end,
                    stem,
                    loop_len,
                    tail_t,
                    stem_gc,
                    stem_mismatch: state.mismatch,
                };
                if cand.stem_gc_fraction() < c.min_stem_gc {
                    continue;
                }
                match best.get(&axis) {
                    Some(prev) if prev.score() >= cand.score() => {}
                    _ => {
                        best.insert(axis, cand);
                    }
                }
            }
        }
    }

    let mut out: Vec<Terminator> = best.into_values().collect();
    out.sort_by(|a, b| {
        b.score()
            .partial_cmp(&a.score())
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.start.cmp(&b.start))
    });
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build `stem` + `loop` + revcomp(stem) + tail.
    fn hairpin(stem: &str, loop_seq: &str, tail: &str) -> Vec<u8> {
        let rc: String = stem
            .chars()
            .rev()
            .map(|c| complement(c as u8) as char)
            .collect();
        format!("{stem}{loop_seq}{rc}{tail}").into_bytes()
    }

    #[test]
    fn finds_a_textbook_terminator() {
        // 8 bp GC-rich stem, 4 nt loop, 8 T.
        let seq = hairpin("GGGCCGCC", "TTCG", "TTTTTTTT");
        let found = find(&seq, &Criteria::default());
        assert!(!found.is_empty(), "nothing found in {found:?}");
        let t = found[0];
        assert_eq!(t.stem, 8);
        assert_eq!(t.loop_len, 4);
        assert_eq!(t.tail_t, 8);
        assert_eq!(t.start, 0);
        assert!(t.stem_gc_fraction() > 0.8);
    }

    /// Both halves are required. A hairpin with no tail is not a terminator.
    #[test]
    fn a_hairpin_without_a_u_tail_is_not_a_terminator() {
        let seq = hairpin("GGGCCGCC", "TTCG", "AAAAAAAA");
        assert!(
            find(&seq, &Criteria::default()).is_empty(),
            "a hairpin that does not release the transcript"
        );
    }

    /// And a U-tail with no hairpin is not one either.
    ///
    /// The obvious sequence to use here is `ACGTACGT...` before the tail, and
    /// it does not work: `ACGT` is its own reverse complement, so that string
    /// is wall-to-wall hairpins. A run of C has no G to pair with and no A for
    /// the tail's T, so it genuinely cannot fold.
    #[test]
    fn a_u_tail_without_a_hairpin_is_not_a_terminator() {
        let seq = b"CCCCCCCCCCCCCCCCCCCCTTTTTTTT".to_vec();
        assert!(
            find(&seq, &Criteria::default()).is_empty(),
            "nothing here can pair"
        );
    }

    /// An AT-rich stem does not stall a polymerase, so it is excluded by the
    /// GC floor even when the shape is right.
    #[test]
    fn an_at_rich_stem_is_rejected() {
        let seq = hairpin("ATATATAT", "TTCG", "TTTTTTTT");
        let found = find(&seq, &Criteria::default());
        assert!(
            found.is_empty(),
            "AT stem should fail the GC floor: {found:?}"
        );
        // With the floor removed, the same shape is found -- so it is the GC
        // criterion doing the work and not an accident of the search.
        let loose = Criteria {
            min_stem_gc: 0.0,
            ..Criteria::default()
        };
        assert!(!find(&seq, &loose).is_empty());
    }

    #[test]
    fn a_stem_shorter_than_asked_for_is_not_reported() {
        // 3 bp stem, below the default floor of 5.
        let seq = hairpin("GCG", "TTCG", "TTTTTTTT");
        assert!(find(&seq, &Criteria::default()).is_empty());
    }

    /// Three is the physical floor for a loop; two must not be reported.
    #[test]
    fn a_loop_below_the_floor_is_not_reported() {
        let seq = hairpin("GGGCCGCC", "TT", "TTTTTTTT");
        let found = find(&seq, &Criteria::default());
        assert!(
            found.iter().all(|t| t.loop_len >= 3),
            "a 2 nt loop cannot close: {found:?}"
        );
    }

    /// One structure, one finding -- the same rule `repeats` follows.
    #[test]
    fn one_hairpin_is_reported_once() {
        let seq = hairpin("GGGCCGCC", "TTCG", "TTTTTTTT");
        let found = find(&seq, &Criteria::default());
        let axes: std::collections::HashSet<u64> = found
            .iter()
            .map(|t| 2 * t.start + 2 * t.stem + t.loop_len)
            .collect();
        assert_eq!(found.len(), axes.len(), "one per axis: {found:#?}");
    }

    #[test]
    fn findings_are_strongest_first() {
        let mut seq = hairpin("GGGCCGCC", "TTCG", "TTTTTTTT");
        seq.extend_from_slice(&[b'A'; 30]);
        // A weaker one: shorter stem, fewer T.
        seq.extend(hairpin("GGCCG", "TTCG", "TTTTAAAA"));
        let found = find(&seq, &Criteria::default());
        assert!(found.len() >= 2, "{found:#?}");
        assert!(
            found[0].score() >= found[1].score(),
            "not sorted: {found:#?}"
        );
    }

    #[test]
    fn rna_is_read_the_same_way() {
        let dna = hairpin("GGGCCGCC", "UUCG", "UUUUUUUU");
        assert!(
            !find(&dna, &Criteria::default()).is_empty(),
            "U must pair as T"
        );
    }

    #[test]
    fn an_empty_or_degenerate_request_finds_nothing() {
        assert!(find(b"", &Criteria::default()).is_empty());
        let zero = Criteria {
            min_stem: 0,
            ..Criteria::default()
        };
        assert!(find(b"GGGCCGCCTTCGGGCGGCCCTTTTTTTT", &zero).is_empty());
    }

    #[test]
    fn a_tail_running_off_the_end_is_counted_over_what_is_there() {
        // Only four bases of tail exist.
        let seq = hairpin("GGGCCGCC", "TTCG", "TTTT");
        let found = find(&seq, &Criteria::default());
        assert!(!found.is_empty());
        assert_eq!(found[0].tail_t, 4, "counted over the bases that exist");
        assert_eq!(found[0].end, seq.len() as u64);
    }
}

#[cfg(test)]
mod real_sequences {
    use super::*;

    /// The T7 terminator, as it sits in every pET vector.
    ///
    /// Synthetic hairpins prove the search works on what the author was
    /// already picturing. This is a real, documented terminator that millions
    /// of constructs rely on, and it is the one case here whose answer was
    /// not chosen by the person writing the test.
    const T7: &[u8] = b"CTAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG";

    #[test]
    fn the_t7_terminator_is_found() {
        let found = find(T7, &Criteria::default());
        assert!(!found.is_empty(), "the T7 terminator must be found");
        let t = found[0];

        // Its parts, measured rather than asserted from memory: the stem must
        // be real base pairing, which is checked here rather than trusted.
        let left: Vec<u8> = T7[t.start as usize..(t.start + t.stem) as usize].to_vec();
        let right_start = t.start + t.stem + t.loop_len;
        let right: Vec<u8> = T7[right_start as usize..(right_start + t.stem) as usize].to_vec();
        let rc: Vec<u8> = right.iter().rev().map(|&b| complement(b)).collect();

        // NOT an equality. The stem is allowed up to `max_mismatch`
        // non-pairing positions and T7's uses them -- asserting a perfect stem
        // here was asserting the contract this module had before it could find
        // a real terminator. What must hold is that the mismatches are counted
        // and within the budget, and that the ends pair.
        let differing = left.iter().zip(&rc).filter(|(a, b)| a != b).count() as u64;
        let c = Criteria::default();
        assert_eq!(
            differing,
            t.stem_mismatch,
            "every non-pairing position must be counted: {} vs {}",
            String::from_utf8_lossy(&left),
            String::from_utf8_lossy(&rc)
        );
        assert!(
            t.stem_mismatch <= c.max_mismatch,
            "{} mismatches, budget {}",
            t.stem_mismatch,
            c.max_mismatch
        );
        // Neither end of a stem may be a mismatch: the outer tip because it
        // would not be stem, the inner because that is a bigger loop.
        assert_eq!(
            (left.first(), left.last()),
            (rc.first(), rc.last()),
            "a stem may not end on a mismatch at either end: {} vs {}",
            String::from_utf8_lossy(&left),
            String::from_utf8_lossy(&rc)
        );

        assert!(t.stem >= 5, "stem was {}", t.stem);
        assert!(t.tail_t >= 4, "the U-tail was {} of 8", t.tail_t);
    }

    /// Reversing the tail destroys it, and the terminator with it. A search
    /// that still found one here would be matching on the hairpin alone.
    #[test]
    fn t7_without_its_tail_is_not_a_terminator() {
        let mut no_tail = T7.to_vec();
        let n = no_tail.len();
        for b in no_tail[n - 8..].iter_mut() {
            *b = b'A';
        }
        let found = find(&no_tail, &Criteria::default());
        assert!(
            found.is_empty(),
            "the hairpin is still there, the terminator is not: {found:#?}"
        );
    }
}
