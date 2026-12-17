//! Repeated and self-complementary stretches: what makes a construct hard to
//! synthesise and hard to keep.
//!
//! # Why these three shapes and not others
//!
//! Each one has a mechanism behind it, and the mechanism is why the threshold
//! is a parameter rather than a constant:
//!
//! * **Homopolymer runs.** A polymerase slips on a run of identical bases, so a
//!   long run is both a synthesis error hotspot and the reason a Sanger read
//!   degrades after one. It is also the single most common cause of a
//!   frameshift appearing between a designed sequence and the clone that comes
//!   back.
//! * **Direct repeats.** Two identical stretches on the same strand recombine,
//!   and in *E. coli* the segment between them is deleted. The cell is not
//!   obliged to keep what you designed, and a repeat long enough to pair is how
//!   it decides not to.
//! * **Inverted repeats.** A stretch followed by its own reverse complement
//!   folds into a hairpin. A hairpin stalls a polymerase, which breaks
//!   synthesis, and a long perfect one is unclonable in a standard strain.
//!
//! # What this does not claim
//!
//! It does not predict whether synthesis will fail or whether a construct will
//! be deleted. Vendors' difficulty criteria are proprietary, strain-dependent
//! and not public, so a tool that printed "this will fail" would be guessing
//! with a confident face. What is reported is the geometry: where the repeats
//! are, how long, and how far apart. The judgement is the reader's.
//!
//! Nor does it fold RNA. An inverted repeat is a *candidate* stem found by
//! exact complementarity; whether it forms depends on free energy, and
//! `pl-design`'s `fold` is where that question belongs.

use std::collections::HashMap;

/// A run of one base repeated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Run {
    /// The base, uppercased.
    pub base: u8,
    /// 0-based offset of the first base of the run.
    pub start: u64,
    pub length: u64,
}

/// Which way the second copy reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// The same sequence again, on the same strand. Recombines and deletes.
    Direct,
    /// The reverse complement. Folds into a hairpin.
    Inverted,
}

/// Two stretches that match.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Repeat {
    pub kind: Kind,
    /// 0-based start of the first copy.
    pub first: u64,
    /// 0-based start of the second copy. For [`Kind::Inverted`] this is the
    /// start of the stretch whose reverse complement matches the first.
    pub second: u64,
    /// Length of the matching stretch.
    pub length: u64,
}

impl Repeat {
    /// Bases between the end of the first copy and the start of the second.
    ///
    /// For an inverted repeat this is the loop a hairpin would close: a short
    /// loop with a long stem is the structure that stalls a polymerase. `None`
    /// when the copies overlap, where "the gap between them" is not a quantity.
    pub fn gap(&self) -> Option<u64> {
        let end = self.first + self.length;
        (self.second >= end).then(|| self.second - end)
    }
}

/// Runs of a single base at least `min_len` long.
///
/// Only `A`, `C`, `G`, `T` and `U` make runs: a stretch of `N` is missing data
/// rather than a homopolymer, and reporting it as one would flag every masked
/// region as a synthesis risk.
pub fn homopolymer_runs(seq: &[u8], min_len: u64) -> Vec<Run> {
    if min_len == 0 {
        return Vec::new();
    }
    let mut out = Vec::new();
    let mut run_base = 0u8;
    let mut run_start = 0u64;
    let mut run_len = 0u64;
    let flush = |out: &mut Vec<Run>, base: u8, start: u64, len: u64| {
        if len >= min_len && matches!(base, b'A' | b'C' | b'G' | b'T' | b'U') {
            out.push(Run {
                base,
                start,
                length: len,
            });
        }
    };
    for (i, &b) in seq.iter().enumerate() {
        let b = b.to_ascii_uppercase();
        if b == run_base && run_len > 0 {
            run_len += 1;
        } else {
            flush(&mut out, run_base, run_start, run_len);
            run_base = b;
            run_start = i as u64;
            run_len = 1;
        }
    }
    flush(&mut out, run_base, run_start, run_len);
    out
}

#[inline]
fn complement(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        other => other,
    }
}

/// `true` for a base that can pair, which is what a repeat has to be made of.
#[inline]
fn pairs(b: u8) -> bool {
    matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'U')
}

/// What a repeat search found, and whether it ran out of budget.
#[derive(Debug, Clone)]
pub struct Found {
    pub repeats: Vec<Repeat>,
    /// The search stopped early. The repeats listed are real; there may be
    /// more.
    ///
    /// Said rather than silently truncated: a highly repetitive sequence has
    /// quadratically many pairs, and a list that looks complete and is not is
    /// worse than a short list that admits it.
    pub capped: bool,
}

/// Maximal direct and inverted repeats at least `min_len` long.
///
/// # How
///
/// Seed and extend. Every `min_len`-mer is indexed, which guarantees that any
/// repeat of at least `min_len` shares at least one seed; matches are then
/// grouped by the **offset** between the two copies and merged, which is what
/// keeps a homopolymer from producing a quadratic number of overlapping
/// findings. Each merged seed is extended outwards while the bases still match,
/// so what comes back is maximal rather than exactly `min_len` long.
///
/// `budget` bounds the seed pairs examined; `Found::capped` says whether it ran
/// out. A budget of 0 means unbounded, which is only safe on a sequence you
/// have already bounded yourself.
///
/// Ambiguous bases never match, not even another copy of themselves: two `N`s
/// are not evidence of a repeat, and a run of `N` would otherwise pair with
/// every other run of `N` in the molecule.
pub fn repeats(seq: &[u8], min_len: usize, budget: usize) -> Found {
    let mut out = Found {
        repeats: Vec::new(),
        capped: false,
    };
    if min_len == 0 || seq.len() < min_len * 2 {
        return out;
    }
    let up: Vec<u8> = seq.iter().map(|b| b.to_ascii_uppercase()).collect();
    let n = up.len();

    // Index every seed of pairable bases.
    let mut index: HashMap<&[u8], Vec<usize>> = HashMap::new();
    for i in 0..=(n - min_len) {
        let w = &up[i..i + min_len];
        if w.iter().all(|&b| pairs(b)) {
            index.entry(w).or_default().push(i);
        }
    }

    let mut spent = 0usize;
    // offset -> the seed starts that match at that offset.
    //
    // EVERY pair, not just consecutive ones. Consecutive pairs look like the
    // cheap option and quietly miss the repeat you are looking for: in
    // `ACGTACGTACGTACGTACGT`-spacer-`ACGTACGTACGTACGTACGT` the seed
    // `ACGTACGTACGT` occurs at 0, 4, 8, 30, 34 and 38, and the only offset
    // that describes the real 20 bp duplication is 30 -- which is the pair
    // (0, 30), never adjacent. `budget` is what bounds this instead, and
    // `capped` is how a reader finds out it bit.
    let mut direct: HashMap<usize, Vec<usize>> = HashMap::new();
    'seeds: for positions in index.values() {
        for (k, &i) in positions.iter().enumerate() {
            for &j in &positions[k + 1..] {
                if budget > 0 && spent >= budget {
                    out.capped = true;
                    break 'seeds;
                }
                spent += 1;
                direct.entry(j - i).or_default().push(i);
            }
        }
    }

    // The reverse complement of each seed, looked up in the same index, gives
    // the inverted repeats.
    let mut inverted: Vec<(usize, usize)> = Vec::new();
    for (w, positions) in &index {
        let rc: Vec<u8> = w.iter().rev().map(|&b| complement(b)).collect();
        if let Some(others) = index.get(&rc[..]) {
            for &i in positions {
                for &j in others {
                    // Each pair once, and never a seed against itself.
                    if i >= j {
                        continue;
                    }
                    if budget > 0 && spent >= budget {
                        out.capped = true;
                        break;
                    }
                    spent += 1;
                    inverted.push((i, j));
                }
            }
        }
    }

    // Merge direct seeds that sit at the same offset, then extend.
    for (d, mut starts) in direct {
        starts.sort_unstable();
        starts.dedup();
        let mut k = 0;
        while k < starts.len() {
            let begin = starts[k];
            let mut end = begin + min_len;
            while k + 1 < starts.len() && starts[k + 1] <= end {
                end = starts[k + 1] + min_len;
                k += 1;
            }
            k += 1;
            // Extend while the two copies agree.
            let (mut a, mut b) = (begin, begin + d);
            let mut len = end - begin;
            while a > 0 && b > 0 && up[a - 1] == up[b - 1] && pairs(up[a - 1]) {
                a -= 1;
                b -= 1;
                len += 1;
            }
            while b + len < n && up[a + len] == up[b + len] && pairs(up[a + len]) {
                len += 1;
            }
            if len >= min_len as u64 as usize {
                out.repeats.push(Repeat {
                    kind: Kind::Direct,
                    first: a as u64,
                    second: b as u64,
                    length: len as u64,
                });
            }
        }
    }

    for (i, j) in inverted {
        // Extend outwards: the first copy leftwards and the second rightwards,
        // because they read towards each other.
        let (mut a, mut b, mut len) = (i, j, min_len);
        while a > 0 && b + len < n && up[a - 1] == complement(up[b + len]) && pairs(up[a - 1]) {
            a -= 1;
            len += 1;
        }
        while a + len < b && up[a + len] == complement(up[b - 1]) && pairs(up[a + len]) && b > 0 {
            b -= 1;
            len += 1;
        }
        if len >= min_len {
            out.repeats.push(Repeat {
                kind: Kind::Inverted,
                first: a as u64,
                second: b as u64,
                length: len as u64,
            });
        }
    }

    // ONE FINDING PER HAIRPIN.
    //
    // Direct repeats are merged by offset above; inverted ones need the same
    // treatment and a different invariant. Seeding every (i, j) whose seeds are
    // reverse complements finds one pair per registration of the same stem, and
    // each extends to a slightly different extent -- so a single 32 bp hairpin
    // came back eleven times, at 32, 31, 30 ... bp, which reads as eleven
    // problems instead of one.
    //
    // What identifies the fold is its axis: the stem pairs `first..first+len`
    // against `second..second+len` read backwards, so `first + second + len` is
    // twice the axis and is the same for every registration of one hairpin.
    // Keep the longest per axis, which is the maximal stem.
    {
        let mut best: HashMap<u64, Repeat> = HashMap::new();
        let mut others = Vec::new();
        for r in out.repeats.drain(..) {
            if r.kind != Kind::Inverted {
                others.push(r);
                continue;
            }
            let axis = r.first + r.second + r.length;
            match best.get(&axis) {
                Some(prev) if prev.length >= r.length => {}
                _ => {
                    best.insert(axis, r);
                }
            }
        }
        out.repeats = others;
        out.repeats.extend(best.into_values());
    }

    // Longest first, then by position, so the worst offender reads first.
    out.repeats.sort_by(|x, y| {
        y.length
            .cmp(&x.length)
            .then(x.first.cmp(&y.first))
            .then(x.second.cmp(&y.second))
    });
    out.repeats.dedup();
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_a_run_and_measures_it() {
        let r = homopolymer_runs(b"ACGAAAAAAAACGT", 8);
        assert_eq!(r.len(), 1);
        assert_eq!(
            r[0],
            Run {
                base: b'A',
                start: 3,
                length: 8
            }
        );
    }

    #[test]
    fn a_run_shorter_than_asked_for_is_not_reported() {
        assert!(homopolymer_runs(b"ACGAAAACGT", 8).is_empty());
    }

    #[test]
    fn a_run_at_either_end_is_still_a_run() {
        assert_eq!(homopolymer_runs(b"AAAAACGT", 5).len(), 1);
        // The `T` of `ACGT` is part of the run that follows it, so the run
        // starts at 3 and is six long -- not five from 4.
        let tail = homopolymer_runs(b"ACGTTTTTT", 5);
        assert_eq!(tail.len(), 1);
        assert_eq!(
            tail[0],
            Run {
                base: b'T',
                start: 3,
                length: 6
            }
        );
    }

    /// A stretch of `N` is missing data, not a homopolymer. Reporting it would
    /// flag every masked region as a synthesis risk.
    #[test]
    fn a_run_of_n_is_not_a_homopolymer() {
        assert!(homopolymer_runs(b"ACGNNNNNNNNACGT", 8).is_empty());
    }

    #[test]
    fn case_does_not_hide_a_run() {
        assert_eq!(homopolymer_runs(b"acgaaaaaaaaCGT", 8).len(), 1);
    }

    #[test]
    fn a_direct_repeat_is_found_and_extended_past_its_seed() {
        // 20 bp repeated, separated by 10.
        let unit = b"ACGTACGTACGTACGTACGT";
        let mut seq = Vec::new();
        seq.extend_from_slice(unit);
        seq.extend_from_slice(b"TTTTTTTTTT");
        seq.extend_from_slice(unit);
        let f = repeats(&seq, 12, 0);
        let d: Vec<_> = f
            .repeats
            .iter()
            .filter(|r| r.kind == Kind::Direct)
            .collect();
        assert!(!d.is_empty(), "the repeat must be found");
        // Maximal: the whole 20, not just the 12-mer seed.
        assert_eq!(d[0].length, 20, "found {:?}", d[0]);
        assert_eq!(d[0].gap(), Some(10));
    }

    #[test]
    fn an_inverted_repeat_is_found() {
        // A 16 bp stem with a 6 nt loop: stretch, loop, reverse complement.
        let stem = b"ACGTACGTAACCGGTT";
        let rc: Vec<u8> = stem.iter().rev().map(|&b| complement(b)).collect();
        let mut seq = Vec::new();
        seq.extend_from_slice(stem);
        seq.extend_from_slice(b"TTCGAA");
        seq.extend_from_slice(&rc);
        let f = repeats(&seq, 12, 0);
        let inv: Vec<_> = f
            .repeats
            .iter()
            .filter(|r| r.kind == Kind::Inverted)
            .collect();
        assert!(!inv.is_empty(), "the hairpin stem must be found: {f:?}");
        assert!(
            inv[0].length >= 16,
            "stem should be at least 16, got {:?}",
            inv[0]
        );
    }

    /// Two runs of `N` are not two copies of anything.
    #[test]
    fn ambiguous_bases_never_pair() {
        let seq = b"NNNNNNNNNNNNNNNNACGTACGTNNNNNNNNNNNNNNNN";
        let f = repeats(seq, 12, 0);
        assert!(f.repeats.is_empty(), "N must not match N: {:?}", f.repeats);
    }

    #[test]
    fn a_sequence_too_short_for_two_copies_has_no_repeats() {
        assert!(repeats(b"ACGTACGT", 12, 0).repeats.is_empty());
        assert!(repeats(b"", 12, 0).repeats.is_empty());
        assert!(repeats(b"ACGTACGTACGTACGT", 0, 0).repeats.is_empty());
    }

    /// The offset-merge is what stops a homopolymer producing a quadratic
    /// number of findings. Without it this sequence yields hundreds.
    #[test]
    fn a_homopolymer_does_not_explode_into_overlapping_findings() {
        let seq = vec![b'A'; 200];
        let f = repeats(&seq, 12, 0);
        assert!(
            f.repeats.len() < 200,
            "offset merging failed: {} findings",
            f.repeats.len()
        );
    }

    #[test]
    fn the_budget_is_reported_rather_than_hidden() {
        let seq = vec![b'A'; 500];
        let f = repeats(&seq, 12, 5);
        assert!(f.capped, "a budget of 5 cannot have examined this sequence");
    }

    #[test]
    fn overlapping_copies_have_no_gap() {
        let r = Repeat {
            kind: Kind::Direct,
            first: 0,
            second: 5,
            length: 10,
        };
        assert_eq!(r.gap(), None, "the copies overlap");
        let s = Repeat {
            kind: Kind::Direct,
            first: 0,
            second: 20,
            length: 10,
        };
        assert_eq!(s.gap(), Some(10));
    }

    /// One hairpin is one finding.
    ///
    /// Every registration of the same stem extends to a different length, so
    /// without collapsing on the fold axis a single 20 bp hairpin reports as a
    /// descending cascade and reads as a dozen separate problems.
    #[test]
    fn a_single_hairpin_is_reported_once() {
        let stem = b"GGCCAATTGGCCAATTGGCC";
        let rc: Vec<u8> = stem.iter().rev().map(|&b| complement(b)).collect();
        let mut seq = Vec::new();
        seq.extend_from_slice(b"ACGTACGTACGTACGTACGTTTTT");
        seq.extend_from_slice(stem);
        seq.extend_from_slice(b"TTCGAA");
        seq.extend_from_slice(&rc);
        let f = repeats(&seq, 14, 0);
        let inv: Vec<_> = f
            .repeats
            .iter()
            .filter(|r| r.kind == Kind::Inverted)
            .collect();
        // Alternative folds of a palindromic stem are legitimately distinct, so
        // this does not demand exactly one -- it demands that the descending
        // cascade of one fold is gone.
        let axes: std::collections::HashSet<u64> =
            inv.iter().map(|r| r.first + r.second + r.length).collect();
        assert_eq!(
            inv.len(),
            axes.len(),
            "one finding per fold axis, got {inv:#?}"
        );
    }

    #[test]
    fn findings_are_ordered_worst_first() {
        let unit20 = b"ACGTACGTACGTACGTACGT";
        let unit14 = b"GGCCAATTGGCCAA";
        let mut seq = Vec::new();
        seq.extend_from_slice(unit20);
        seq.extend_from_slice(b"TTTTT");
        seq.extend_from_slice(unit20);
        seq.extend_from_slice(b"TTTTT");
        seq.extend_from_slice(unit14);
        seq.extend_from_slice(b"AAAAA");
        seq.extend_from_slice(unit14);
        let f = repeats(&seq, 12, 0);
        assert!(f.repeats.len() >= 2);
        assert!(
            f.repeats[0].length >= f.repeats[1].length,
            "longest first: {:?}",
            f.repeats
        );
    }
}
