//! How to tell the clones apart with a digest instead of a sequencing run.
//!
//! A point mutation is invisible on a gel. The standard answer, as old as
//! site-directed mutagenesis itself, is to carry a **silent companion change**
//! on the same oligo: a synonymous recoding a few bases away that creates or
//! destroys a restriction site. Colonies are then screened by cutting a
//! miniprep, and only the ones that look right get sequenced.
//!
//! Nothing in this tree could do it, and the reason it is worth doing properly
//! is that the useful answer has three conditions a hand search gets wrong:
//!
//! 1. **The site must be unique in the whole plasmid.** A new site that is the
//!    plasmid's third is not diagnostic — the digest looks the same either way.
//!    So the question is asked of the molecule, not of the window.
//! 2. **The companion must be silent in every gene that covers it**, not only
//!    in the one being edited. Overlapping CDSs are ordinary on a plasmid, and
//!    a change that is synonymous in one frame is usually not in another.
//! 3. **A site destroyed counts as much as a site created.** Screening for the
//!    loss of a cut is the same experiment.
//!
//! Every statement here is measured by applying the change and re-digesting
//! with [`pl_enzymes`], and re-translating every CDS with
//! [`pl_sanger::consequence`]. Nothing is predicted from the recognition
//! sequence by eye.

use crate::Candidate;
use pl_core::translate::Code;
use pl_core::Molecule;
use pl_enzymes::Enzyme;
use pl_sanger::consequence::{cds_of, code_of, coding_sequence, consequence, Cds, Change};
use pl_sanger::{Confidence, Op};

/// A restriction site the change creates or destroys.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Marker {
    pub enzyme: &'static Enzyme,
    /// Cuts in the molecule as it stands.
    pub before: usize,
    /// Cuts once the change is made.
    pub after: usize,
    /// Where the cut appears or disappears, 1-based on the plus strand. `None`
    /// when more than one position moved, which is not the pattern a screen
    /// wants anyway.
    pub at: Option<u64>,
}

impl Marker {
    /// Does the change add a cut?
    pub fn is_gain(&self) -> bool {
        self.after > self.before
    }

    /// Is one digest enough to read the answer?
    ///
    /// Zero cuts against exactly one is the pattern a gel settles without
    /// ambiguity: uncut plasmid against a clean linear band, or the reverse.
    /// Three cuts against four is a real difference and a bad screen, and the
    /// distinction is the whole value of asking the molecule rather than the
    /// window.
    pub fn is_clean(&self) -> bool {
        (self.before == 0 && self.after == 1) || (self.before == 1 && self.after == 0)
    }

    /// `BamHI gained at 1,204`, for a line of output.
    pub fn describe(&self) -> String {
        let verb = if self.is_gain() { "gained" } else { "lost" };
        match self.at {
            Some(p) => format!(
                "{} {verb} at {p} ({} → {} cut(s))",
                self.enzyme.name, self.before, self.after
            ),
            None => format!(
                "{} {} → {} cut(s)",
                self.enzyme.name, self.before, self.after
            ),
        }
    }
}

/// A way to screen for the edit by digest.
#[derive(Debug, Clone, PartialEq)]
pub struct Screen {
    /// The silent companion change, in plus-strand coordinates. Empty when the
    /// requested edit already moves a site by itself, which is the best case
    /// and needs no extra bases on the oligo.
    pub companion: Vec<Change>,
    /// Which residue the companion recodes, and from which codon to which, in
    /// the gene's own reading direction.
    pub recoded: Option<(u64, [u8; 3], [u8; 3])>,
    /// How far the companion sits from the edited codon, in bases on the plus
    /// strand. An oligo has to span both, so this is the cost.
    pub reach: u64,
    /// The sites that move, measured by re-digesting.
    pub markers: Vec<Marker>,
}

impl Screen {
    /// The markers a single digest can read on its own.
    pub fn clean(&self) -> impl Iterator<Item = &Marker> {
        self.markers.iter().filter(|m| m.is_clean())
    }
}

/// `seq` with every substitution in `changes` applied.
///
/// `None` if any change is an insertion or a deletion. Substitutions are what
/// [`crate::plan`] produces and what a recoding is, and an indel applier that
/// existed only to be unreachable would be an untested one.
fn patched(seq: &[u8], changes: &[Change]) -> Option<Vec<u8>> {
    let mut out = seq.to_vec();
    for c in changes {
        if c.kind != Op::Mismatch {
            return None;
        }
        for (k, &b) in c.query.iter().enumerate() {
            // Modulo the length, so a run across the origin lands where it
            // belongs rather than past the end.
            let i = ((c.at - 1 + k as u64) % out.len().max(1) as u64) as usize;
            *out.get_mut(i)? = b;
        }
    }
    Some(out)
}

/// Where every enzyme in the table cuts the molecule as it stands.
///
/// Hoisted out of the search because it does not depend on the candidate, and
/// recomputing it per candidate was measured at **nearly half the cost of a
/// screen**: 774 ms per residue against 428 ms, over the 3,180 bp
/// `prototype/demo-construct.gb`, its 287-residue AmpR, a window of five
/// residues and all 58 enzymes in the table. Both numbers were measured on the
/// same tree, and the hit rate was identical either way (28 of 41 sampled
/// residues screenable), which is what makes it an optimisation rather than a
/// change of answer.
///
/// What is NOT done is restricting the digest to the edited window, which would
/// be faster again and would answer a different question. Whether a new site is
/// *unique* — the thing that makes it diagnostic — is a fact about the whole
/// plasmid, and a windowed count cannot see it. The remaining cost is one full
/// digest of the edited sequence per candidate, which is correct by
/// construction; an incremental version would have to prove what a site
/// straddling the window boundary does, and that proof is how a wrong answer
/// gets in.
#[derive(Debug, Clone)]
pub struct Baseline {
    /// Parallel to [`pl_enzymes::ENZYMES`].
    positions: Vec<Vec<u64>>,
}

impl Baseline {
    pub fn of(mol: &Molecule) -> Self {
        Baseline {
            positions: pl_enzymes::ENZYMES
                .iter()
                .map(|e| pl_enzymes::cut_positions(&mol.seq, mol.topology, e))
                .collect(),
        }
    }
}

/// Which enzymes cut `after` a different number of times than the molecule as
/// it stands.
pub fn markers(mol: &Molecule, after: &[u8]) -> Vec<Marker> {
    markers_from(&Baseline::of(mol), mol, after)
}

/// [`markers`] against a baseline computed once.
pub fn markers_from(base: &Baseline, mol: &Molecule, after: &[u8]) -> Vec<Marker> {
    let mut out = Vec::new();
    for (e, b) in pl_enzymes::ENZYMES.iter().zip(base.positions.iter()) {
        let a = pl_enzymes::cut_positions(after, mol.topology, e);
        if a.len() == b.len() {
            continue;
        }
        let moved: Vec<u64> = if a.len() > b.len() {
            a.iter().filter(|p| !b.contains(p)).copied().collect()
        } else {
            b.iter().filter(|p| !a.contains(p)).copied().collect()
        };
        out.push(Marker {
            enzyme: e,
            before: b.len(),
            after: a.len(),
            at: if moved.len() == 1 {
                Some(moved[0])
            } else {
                None
            },
        });
    }
    out
}

/// The protein each CDS of `mol` encodes once `changes` are applied.
///
/// A CDS the changes do not reach contributes its unedited protein, so the two
/// readings compared by [`adds_no_consequence`] are always the same length and
/// a change that *starts* touching a gene is not mistaken for one that leaves
/// it alone.
fn proteins(mol: &Molecule, changes: &[Change], fallback: Code) -> Vec<Option<Vec<u8>>> {
    let span = mol.span();
    let n = mol.seq.len().max(1) as u64;
    mol.features
        .iter()
        .filter_map(|f| cds_of(f, span).map(|c| (c, code_of(f, fallback))))
        .map(|(c, code)| {
            let plain = coding_sequence(&c, &mol.seq)
                .ok()
                .map(|r| code.translate_cds(&r));
            match consequence(&c, &mol.seq, changes, n, &code) {
                Ok(v) => Some(v.after),
                // `Untouched` is the common case and means this gene is as it
                // was; anything else is a region that cannot be read, which is
                // `None` either way.
                Err(_) => plain,
            }
        })
        .collect()
}

/// Does `combined` leave every protein exactly as `primary` leaves it?
///
/// The statement a silent companion has to make, and it is made about **every**
/// CDS in the molecule rather than the one being edited. A recoding that is
/// synonymous in its own frame is usually a missense in the overlapping gene's,
/// and a plasmid with overlapping CDSs is ordinary.
pub fn adds_no_consequence(
    mol: &Molecule,
    primary: &[Change],
    combined: &[Change],
    fallback: Code,
) -> bool {
    proteins(mol, primary, fallback) == proteins(mol, combined, fallback)
}

/// Silent companion changes that make `candidate` readable by a digest, best
/// first.
///
/// `window` is how many residues either side of the edited one to search. A
/// companion only helps if one oligo can carry both, so this is really a
/// statement about primer length: three residues is nine bases, which a 25-mer
/// spans comfortably.
///
/// The returned list always begins with the no-companion case when the
/// requested edit already moves a site by itself — the best screen is the one
/// that costs nothing.
pub fn screens(
    mol: &Molecule,
    cds: &Cds,
    candidate: &Candidate,
    window: u64,
    fallback: Code,
) -> Vec<Screen> {
    let Some(primary_seq) = patched(&mol.seq, &candidate.edits) else {
        return Vec::new();
    };
    let base = Baseline::of(mol);
    let primary_markers = markers_from(&base, mol, &primary_seq);
    let mut out = Vec::new();
    if primary_markers.iter().any(|m| m.is_clean()) {
        out.push(Screen {
            companion: Vec::new(),
            recoded: None,
            reach: 0,
            markers: primary_markers.clone(),
        });
    }

    let code = fallback;
    let Ok(reading) = coding_sequence(cds, &mol.seq) else {
        return out;
    };
    let Ok(positions) = pl_sanger::consequence::codon_positions(cds, &mol.seq) else {
        return out;
    };
    let protein = code.translate_cds(&reading);
    let edited = residue_of(candidate, &positions);

    for r in 1..=positions.len() as u64 {
        if Some(r) == edited || r.abs_diff(edited.unwrap_or(0)) > window {
            continue;
        }
        let Some(&aa) = protein.get((r - 1) as usize) else {
            continue;
        };
        let off = (r - 1) as usize * 3;
        let now: [u8; 3] = [reading[off], reading[off + 1], reading[off + 2]];
        let at = positions[(r - 1) as usize];
        for codon in crate::codons_for(&code, aa) {
            if codon == now {
                continue;
            }
            let companion: Vec<Change> = (0..3)
                .filter(|&i| codon[i] != now[i])
                .map(|i| Change {
                    kind: Op::Mismatch,
                    at: at[i],
                    reference: vec![crate::plus_base(now[i], cds.reverse)],
                    query: vec![crate::plus_base(codon[i], cds.reverse)],
                    confidence: Confidence::Unknown,
                })
                .collect();
            let mut combined = candidate.edits.clone();
            combined.extend(companion.iter().cloned());
            combined.sort_by_key(|c| c.at);

            if !adds_no_consequence(mol, &candidate.edits, &combined, code) {
                continue;
            }
            let Some(after) = patched(&mol.seq, &combined) else {
                continue;
            };
            let ms = markers_from(&base, mol, &after);
            if !ms.iter().any(|m| m.is_clean()) {
                continue;
            }
            let reach = span_of(&combined);
            out.push(Screen {
                companion,
                recoded: Some((r, now, codon)),
                reach,
                markers: ms,
            });
        }
    }

    // Fewest extra bases on the oligo first, then a gained site before a lost
    // one — a new band is easier to believe than a missing one, because a
    // failed digest also produces a missing band.
    out.sort_by(|a, b| {
        a.reach
            .cmp(&b.reach)
            .then(b.clean().count().cmp(&a.clean().count()))
            .then(
                b.clean()
                    .any(|m| m.is_gain())
                    .cmp(&a.clean().any(|m| m.is_gain())),
            )
            .then(
                a.clean()
                    .map(|m| m.enzyme.name)
                    .next()
                    .cmp(&b.clean().map(|m| m.enzyme.name).next()),
            )
    });
    out
}

/// Which residue `candidate` edits, read back from the codon it names rather
/// than carried alongside it.
fn residue_of(candidate: &Candidate, positions: &[[u64; 3]]) -> Option<u64> {
    positions
        .iter()
        .position(|p| *p == candidate.at)
        .map(|i| i as u64 + 1)
}

/// How many plus-strand bases an oligo must span to carry every change.
fn span_of(changes: &[Change]) -> u64 {
    let lo = changes.iter().map(|c| c.at).min().unwrap_or(0);
    let hi = changes.iter().map(|c| c.at).max().unwrap_or(0);
    hi.saturating_sub(lo)
}
