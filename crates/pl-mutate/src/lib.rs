//! Which DNA change makes the protein change you asked for.
//!
//! [`pl_sanger::consequence`] answers one direction: here is a change, here is
//! what it does to the protein. This answers the other: here is the protein
//! change you want, here are the DNA changes that produce it, and here is what
//! this molecule itself says about each one.
//!
//! # Why a plan is verified rather than computed
//!
//! The arithmetic is easy and the coordinates are not. "Residue 45" is a
//! statement about three specific bases, and which three depends on the
//! strand, on `/codon_start`, on whether the gene crosses the origin and on
//! how its `join(...)` splices. Every one of those is a chance to produce a
//! codon that encodes the right residue at the wrong place — which looks
//! exactly like a correct answer until someone orders the primer.
//!
//! So nothing here asserts an effect. Each candidate is applied to the
//! molecule and the coding sequence re-extracted and re-translated by
//! [`pl_sanger::consequence::consequence`], and what that reports is what is
//! reported: [`Candidate::effect`], [`Candidate::residue_after`] and
//! [`Candidate::collateral`] are measurements. A candidate that does not
//! deliver what was asked is kept and labelled, not dropped — a short list and
//! a wrong list look the same, and [`Candidate::delivers`] is the one-line
//! check a caller writes instead of trusting the order.
//!
//! # Where the preference comes from
//!
//! Several codons encode most residues, and which to pick is a question about
//! the host. This crate does not carry a host table. It measures the molecule's
//! own annotated CDSs — the construct in front of you is, after all, a sample
//! of what its host expresses well enough to have been cloned — and ranks by
//! that, reporting [`Plan::counted`] so a reader can discount a preference
//! measured over nine codons.
//!
//! # What this does not do
//!
//! It does not apply anything. A [`Plan`] is a list of
//! [`pl_sanger::Discrepancy`]-shaped [`Change`]s in plus-strand coordinates,
//! which is what [`pl_core::oplog`] takes and what a mutagenesis primer is
//! built from. Choosing one and editing the molecule belongs to whoever is
//! holding it.

pub mod screen;

use pl_core::translate::Code;
use pl_core::Molecule;
use pl_sanger::consequence::{
    coding_parts, coding_sequence, codon_positions, consequence, Cds, Change, Effect, NoConsequence,
};
use pl_sanger::{Confidence, Op};

/// One way to spell the requested residue, and what this molecule says about
/// it.
#[derive(Debug, Clone, PartialEq)]
pub struct Candidate {
    /// Plus-strand positions of the codon's three bases, 1-based, **in
    /// translation order** — so they descend on a minus-strand gene.
    pub at: [u64; 3],
    /// The codon as the gene reads it now, 5'→3' on the coding strand.
    pub from: [u8; 3],
    /// The codon proposed, same orientation.
    pub to: [u8; 3],
    /// How many of the three bases differ. One is what a primer wants.
    pub swaps: u8,
    /// How often `to` appears per thousand codons of this molecule's own CDSs.
    pub per_thousand: f64,
    /// `to`'s RSCU within its synonymous family, where the family has more than
    /// one member. `None` for Met and Trp, which have no alternative to prefer.
    pub rscu: Option<f64>,
    /// What applying this does to the protein, **as measured** by
    /// re-translating.
    pub effect: Effect,
    /// The residue the re-translation actually produced at the requested
    /// position, or `None` if the protein no longer reaches it.
    pub residue_after: Option<u8>,
    /// Residues other than the requested one that changed.
    ///
    /// A substitution inside one codon cannot reach another residue, so this is
    /// zero for every correct candidate — which is exactly why it is reported.
    /// A non-zero value is a coordinate error, and the alternative to measuring
    /// it is trusting that there is never one.
    pub collateral: usize,
    /// The change, in plus-strand coordinates, one entry per differing base,
    /// ascending.
    ///
    /// One per base rather than one merged run because a primer and an
    /// [`pl_core::oplog`] operation both want the bases, and merging a pair
    /// that straddles the origin of a circular molecule is a separate problem
    /// that [`pl_sanger::consequence::merge`] already solves for whoever wants
    /// the display form.
    pub edits: Vec<Change>,
}

impl Candidate {
    /// Does applying this really produce `want` at the requested residue, and
    /// leave every other residue alone?
    ///
    /// Both halves are measurements, so this is a check and not a restatement
    /// of the request.
    ///
    /// **It is not a verdict on the protein.** Putting an alanine at residue 1
    /// of a gene really does put an alanine at residue 1, and also destroys
    /// the start codon, so this returns `true` while [`Candidate::effect`]
    /// reports [`Effect::StartLost`]. The two are different questions and a
    /// caller has to read both: this one is "is what I asked for there", and
    /// `effect` is "what did it cost". Folding the second into the first would
    /// also refuse the request a knockout is made of, where the damage is the
    /// point.
    pub fn delivers(&self, want: u8) -> bool {
        self.residue_after == Some(want) && self.collateral == 0
    }

    /// `AAA → GAA`, for a line of output.
    pub fn describe(&self) -> String {
        format!(
            "{} → {} at {}",
            String::from_utf8_lossy(&self.from),
            String::from_utf8_lossy(&self.to),
            self.at
                .iter()
                .map(|p| p.to_string())
                .collect::<Vec<_>>()
                .join(","),
        )
    }
}

/// Every way to make one requested change, best first.
#[derive(Debug, Clone, PartialEq)]
pub struct Plan {
    /// The coding region, named as the file names it.
    pub cds: String,
    /// The residue asked about, 1-based in this CDS's own protein.
    pub residue: u64,
    /// How many residues that protein has, so "residue 300 of 287" can be said
    /// rather than guessed at.
    pub residues: u64,
    /// The residue there now.
    pub from: u8,
    /// The residue asked for. Equal to `from` for a silent recoding.
    pub to: u8,
    /// How many codons the preference was measured over. A reader is entitled
    /// to discount a preference drawn from one short gene.
    pub counted: u64,
    /// Ranked: candidates that deliver first, then fewest base swaps, then the
    /// codon this molecule uses most.
    pub candidates: Vec<Candidate>,
}

impl Plan {
    /// Is this a recoding that leaves the protein alone?
    pub fn is_silent(&self) -> bool {
        self.from == self.to
    }

    /// The candidates that were measured to do what was asked.
    pub fn delivered(&self) -> impl Iterator<Item = &Candidate> {
        let want = self.to;
        self.candidates.iter().filter(move |c| c.delivers(want))
    }
}

/// Why no plan could be made.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PlanError {
    /// The protein does not reach that residue.
    NoSuchResidue { residue: u64, of: u64 },
    /// Residue 0, which does not exist in 1-based counting.
    ZeroResidue,
    /// Not a residue this genetic code can encode. Carries the letter asked
    /// for, because a typo is the likely cause and naming it is the fix.
    NotEncodable(u8),
    /// The coding region itself could not be read.
    Region(NoConsequence),
    /// The code has no codon for a residue it nonetheless lists — impossible
    /// for the NCBI tables and reported rather than panicked on.
    NoCodonFor(u8),
}

impl std::fmt::Display for PlanError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            PlanError::NoSuchResidue { residue, of } => {
                write!(f, "residue {residue} of a protein {of} residues long")
            }
            PlanError::ZeroResidue => write!(f, "residues are counted from 1"),
            PlanError::NotEncodable(aa) => write!(
                f,
                "`{}` is not a residue this genetic code encodes",
                *aa as char
            ),
            PlanError::Region(e) => write!(f, "{e}"),
            PlanError::NoCodonFor(aa) => write!(
                f,
                "this genetic code lists `{}` but has no codon for it",
                *aa as char
            ),
        }
    }
}

impl std::error::Error for PlanError {}

/// The codons `code` reads as `aa`, in NCBI order.
///
/// `*` is a residue here, because asking for a premature stop is a real request
/// — it is how a knockout is made — and refusing it would leave the one caller
/// who wants it to build the codon by hand.
pub(crate) fn codons_for(code: &Code, aa: u8) -> Vec<[u8; 3]> {
    let want = aa.to_ascii_uppercase();
    code.amino_acids()
        .bytes()
        .enumerate()
        .filter(|(_, b)| b.to_ascii_uppercase() == want)
        .map(|(i, _)| pl_seqstat::codon::codon_at(i))
        .collect()
}

/// The codons `code` will initiate translation at.
///
/// Used only for residue 1, and only to widen the list — never to narrow it.
/// A bacterial gene that starts `GTG` or `TTG` is ordinary (`tet(A)` does), so
/// an alternative start is a legitimate recoding of a start codon, and whether
/// it survives is decided by the same re-translation as everything else: under
/// a code where `GTG` does not initiate, swapping `ATG` for it verifies as
/// [`Effect::StartLost`] and sorts last, labelled.
fn start_codons(code: &Code) -> Vec<[u8; 3]> {
    code.start_codons()
        .bytes()
        .enumerate()
        .filter(|(_, b)| *b == b'M')
        .map(|(i, _)| pl_seqstat::codon::codon_at(i))
        .collect()
}

/// Codon preference measured from `mol`'s own annotated CDSs.
///
/// Public because the number is worth showing beside a plan, and because a
/// caller that already computed it should not pay for it twice.
pub fn usage(mol: &Molecule, code: &Code) -> pl_seqstat::codon::CodonUsage {
    let (parts, _unreadable) = coding_parts(mol);
    pl_seqstat::codon::CodonUsage::of_parts(&parts, *code)
}

/// What `mol`'s plus strand should read at `at` for the gene to read `base`.
pub(crate) fn plus_base(base: u8, reverse: bool) -> u8 {
    if reverse {
        pl_core::reverse_complement(&[base])[0]
    } else {
        base
    }
}

/// How to make residue `residue` of `cds` read `to`.
///
/// Pass `to == from` for a silent recoding — every other codon for the residue
/// already there, which is what a diagnostic restriction site is cut from.
///
/// `code` is the fallback table; a CDS carrying its own `/transl_table` should
/// be resolved through [`pl_sanger::consequence::code_of`] before calling, the
/// same way [`pl_sanger::consequence::effects`] does.
pub fn plan(
    mol: &Molecule,
    cds: &Cds,
    residue: u64,
    to: u8,
    code: &Code,
) -> Result<Plan, PlanError> {
    if residue == 0 {
        return Err(PlanError::ZeroResidue);
    }
    let reading = coding_sequence(cds, &mol.seq).map_err(PlanError::Region)?;
    let protein = code.translate_cds(&reading);
    let residues = protein.len() as u64;
    let Some(&from) = protein.get((residue - 1) as usize) else {
        return Err(PlanError::NoSuchResidue {
            residue,
            of: residues,
        });
    };

    let want = to.to_ascii_uppercase();
    if !code
        .amino_acids()
        .bytes()
        .any(|b| b.to_ascii_uppercase() == want)
    {
        return Err(PlanError::NotEncodable(to));
    }

    let positions = codon_positions(cds, &mol.seq).map_err(PlanError::Region)?;
    // `translate_cds` yields one residue per whole codon, so a residue that
    // exists has a codon — but reading it from `positions` rather than assuming
    // the index is what keeps a partial trailing codon from being indexed into.
    let Some(&at) = positions.get((residue - 1) as usize) else {
        return Err(PlanError::NoSuchResidue {
            residue,
            of: positions.len() as u64,
        });
    };
    let base = (residue - 1) as usize * 3;
    let now: [u8; 3] = [reading[base], reading[base + 1], reading[base + 2]];

    let mut wanted = codons_for(code, want);
    // Only when the request is to KEEP the residue. `translate_cds` reads the
    // first codon of an initiating gene as Met whatever it spells, so an
    // alternative start is an alternative spelling of residue 1 and nothing
    // else. Widening unconditionally offered `CTG` — a table 1 start — to
    // someone asking for an alanine at residue 1, where it delivers a
    // methionine; the engine must not propose a codon that cannot encode what
    // was asked for.
    if residue == 1 && want == from && code.is_start(&now) {
        for c in start_codons(code) {
            if !wanted.contains(&c) {
                wanted.push(c);
            }
        }
    }
    if wanted.is_empty() {
        return Err(PlanError::NoCodonFor(to));
    }

    let u = usage(mol, code);
    let rows = u.rows(*code);
    let n = mol.seq.len().max(1) as u64;

    let mut candidates = Vec::new();
    for codon in wanted {
        if codon == now {
            continue; // not a change
        }
        let mut edits: Vec<Change> = (0..3)
            .filter(|&i| codon[i] != now[i])
            .map(|i| Change {
                kind: Op::Mismatch,
                at: at[i],
                reference: vec![plus_base(now[i], cds.reverse)],
                query: vec![plus_base(codon[i], cds.reverse)],
                // There is no chromatogram behind a plan, and `Low` is a
                // measurement rather than an absence — see `Confidence`.
                confidence: Confidence::Unknown,
            })
            .collect();
        edits.sort_by_key(|c| c.at);
        let swaps = edits.len() as u8;

        let (effect, residue_after, collateral) = match consequence(cds, &mol.seq, &edits, n, code)
        {
            Ok(c) => {
                let after = c.after.get((residue - 1) as usize).copied();
                let collateral = c
                    .before
                    .iter()
                    .zip(c.after.iter())
                    .enumerate()
                    .filter(|(i, (a, b))| *i != (residue - 1) as usize && a != b)
                    .count();
                (c.effect, after, collateral)
            }
            // `Untouched` here would mean the edits did not reach the region
            // their own coordinates came from, which is the coordinate error
            // this field exists to catch. Reported as such rather than hidden.
            Err(_) => (Effect::Synonymous, None, usize::MAX),
        };

        let row = pl_seqstat::codon::codon_index(&codon).and_then(|i| {
            rows.iter()
                .find(|r| pl_seqstat::codon::codon_index(&r.codon) == Some(i))
        });
        candidates.push(Candidate {
            at,
            from: now,
            to: codon,
            swaps,
            per_thousand: row.map(|r| r.per_thousand).unwrap_or(0.0),
            rscu: row.and_then(|r| r.rscu),
            effect,
            residue_after,
            collateral,
            edits,
        });
    }

    candidates.sort_by(|a, b| {
        b.delivers(want)
            .cmp(&a.delivers(want))
            // `Effect` is ordered least severe first, so this is "least damage
            // first" and it comes BEFORE the base count. A candidate that
            // delivers the residue can still cost the start codon, and a
            // cheaper primer is not worth a protein that no longer initiates.
            .then(a.effect.cmp(&b.effect))
            .then(a.swaps.cmp(&b.swaps))
            .then(
                b.rscu
                    .unwrap_or(f64::NEG_INFINITY)
                    .partial_cmp(&a.rscu.unwrap_or(f64::NEG_INFINITY))
                    .unwrap_or(std::cmp::Ordering::Equal),
            )
            .then(a.to.cmp(&b.to))
    });

    Ok(Plan {
        cds: cds.name.clone(),
        residue,
        residues,
        from,
        to: want,
        counted: u.counted,
        candidates,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use pl_core::{Feature, Segment, Strand, Topology};

    /// `M K G F P E C D *` — the same nine codons `consequence`'s own tests
    /// use, so a disagreement between the two crates is visible.
    const CODING: &[u8] = b"ATGAAAGGGTTTCCCGAATGCGATTAA";
    const FLANK: &[u8] = b"GGGGGGGGGG";

    fn molecule(seq: Vec<u8>, reverse: bool) -> Molecule {
        Molecule {
            seq,
            features: vec![Feature {
                kind: "CDS".into(),
                name: "testGene".into(),
                strand: if reverse {
                    Strand::Reverse
                } else {
                    Strand::Forward
                },
                segments: vec![Segment {
                    start: 11,
                    end: 37,
                    color: None,
                    translated: true,
                    kind: "CDS".into(),
                }],
                qualifiers: Vec::new(),
            }],
            topology: Topology::Linear,
            ..Default::default()
        }
    }

    fn fwd() -> Molecule {
        molecule([FLANK, CODING, FLANK].concat(), false)
    }

    fn rev() -> Molecule {
        molecule(
            [FLANK, &pl_core::reverse_complement(CODING)[..], FLANK].concat(),
            true,
        )
    }

    fn cds(mol: &Molecule) -> Cds {
        pl_sanger::consequence::cds_of(&mol.features[0], mol.span()).expect("a CDS")
    }

    fn code() -> Code {
        pl_core::translate::table(1).expect("the standard code exists")
    }

    // --- the coordinate check, which is why this crate verifies -------------

    #[test]
    fn every_edit_names_the_base_the_molecule_actually_holds() {
        // The test that would catch a strand, `/codon_start` or origin error
        // without knowing which one it was: whatever `reference` an edit
        // claims, the molecule's plus strand must really read it at that
        // position. Any mis-mapping produces a codon that encodes the right
        // residue at the wrong three bases, which is otherwise indistinguish-
        // able from a correct answer.
        for mol in [fwd(), rev()] {
            let c = cds(&mol);
            for residue in 1..=9u64 {
                for to in *b"AEL*M" {
                    let Ok(p) = plan(&mol, &c, residue, to, &code()) else {
                        continue;
                    };
                    for cand in &p.candidates {
                        for e in &cand.edits {
                            assert_eq!(
                                mol.seq[(e.at - 1) as usize],
                                e.reference[0],
                                "{} residue {residue}->{}: edit at {} claims {} but the \
                                 molecule reads {}",
                                if c.reverse { "reverse" } else { "forward" },
                                to as char,
                                e.at,
                                e.reference[0] as char,
                                mol.seq[(e.at - 1) as usize] as char,
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn every_delivered_candidate_really_delivers() {
        for mol in [fwd(), rev()] {
            let c = cds(&mol);
            for residue in 1..=9u64 {
                for to in *b"AELW*" {
                    let Ok(p) = plan(&mol, &c, residue, to, &code()) else {
                        continue;
                    };
                    for cand in p.delivered() {
                        assert_eq!(cand.residue_after, Some(to));
                        assert_eq!(cand.collateral, 0, "{}", cand.describe());
                        assert!(
                            cand.swaps >= 1 && cand.swaps <= 3,
                            "a codon has three bases: {}",
                            cand.describe()
                        );
                    }
                }
            }
        }
    }

    // --- the plain cases ----------------------------------------------------

    #[test]
    fn a_missense_is_offered_as_the_codons_the_code_allows() {
        let mol = fwd();
        // Residue 2 is K (AAA). Glutamate is GAA and GAG.
        let p = plan(&mol, &cds(&mol), 2, b'E', &code()).unwrap();
        assert_eq!(p.from, b'K');
        assert_eq!(p.to, b'E');
        assert_eq!(p.residues, 9);
        let offered: Vec<String> = p
            .candidates
            .iter()
            .map(|c| String::from_utf8_lossy(&c.to).into_owned())
            .collect();
        assert_eq!(offered, vec!["GAA", "GAG"], "both and only both");
        // AAA -> GAA is one base; AAA -> GAG is two. The cheaper one ranks
        // first, which is the whole point of the order.
        assert_eq!(p.candidates[0].swaps, 1);
        assert_eq!(p.candidates[0].effect, Effect::Missense);
        assert_eq!(p.candidates[0].at, [14, 15, 16]);
        assert_eq!(p.candidates[0].edits.len(), 1);
        assert_eq!(p.candidates[0].edits[0].at, 14);
    }

    #[test]
    fn a_minus_strand_gene_is_edited_on_the_plus_strand() {
        let mol = rev();
        let p = plan(&mol, &cds(&mol), 2, b'E', &code()).unwrap();
        let best = &p.candidates[0];
        assert_eq!(best.from, *b"AAA");
        assert_eq!(best.to, *b"GAA");
        // The gene reads 3'->5' on the stored strand, so residue 2's codon is
        // at descending plus-strand coordinates and its first base is the
        // highest of the three.
        assert_eq!(best.at, [34, 33, 32]);
        assert_eq!(best.edits.len(), 1);
        assert_eq!(best.edits[0].at, 34);
        // A -> G on the gene is T -> C on the plus strand.
        assert_eq!(best.edits[0].reference, b"T");
        assert_eq!(best.edits[0].query, b"C");
        assert!(best.delivers(b'E'));
    }

    #[test]
    fn a_silent_recoding_offers_the_other_codons_and_keeps_the_protein() {
        let mol = fwd();
        // Residue 5 is P (CCC): three other prolines.
        let p = plan(&mol, &cds(&mol), 5, b'P', &code()).unwrap();
        assert!(p.is_silent());
        assert_eq!(p.candidates.len(), 3, "CCA CCG CCT, and not CCC itself");
        for c in &p.candidates {
            assert_eq!(c.effect, Effect::Synonymous, "{}", c.describe());
            assert_eq!(c.residue_after, Some(b'P'));
            assert_eq!(c.swaps, 1, "a proline family differs in one base");
        }
    }

    #[test]
    fn a_premature_stop_is_a_request_this_answers() {
        // How a knockout is made, so refusing `*` would be refusing the use.
        let mol = fwd();
        let p = plan(&mol, &cds(&mol), 3, b'*', &code()).unwrap();
        let best = &p.candidates[0];
        assert!(best.delivers(b'*'));
        assert_eq!(best.effect, Effect::Nonsense);
    }

    #[test]
    fn the_preference_is_measured_over_this_molecules_own_codons() {
        let mol = fwd();
        let p = plan(&mol, &cds(&mol), 2, b'E', &code()).unwrap();
        // Nine codons, and the number is reported so a reader can discount a
        // preference drawn from one short gene rather than be sold it.
        assert_eq!(p.counted, 9);
        // GAA appears once in those nine; GAG never.
        let gaa = p.candidates.iter().find(|c| c.to == *b"GAA").unwrap();
        let gag = p.candidates.iter().find(|c| c.to == *b"GAG").unwrap();
        assert!(gaa.per_thousand > 0.0, "GAA is in this gene");
        assert_eq!(gag.per_thousand, 0.0, "GAG is not");
        assert_eq!(gaa.rscu, Some(2.0), "one of one used, family of two");
    }

    // --- the refusals -------------------------------------------------------

    #[test]
    fn a_residue_past_the_end_is_told_how_long_the_protein_is() {
        let mol = fwd();
        assert_eq!(
            plan(&mol, &cds(&mol), 30, b'A', &code()),
            Err(PlanError::NoSuchResidue { residue: 30, of: 9 })
        );
        assert_eq!(
            plan(&mol, &cds(&mol), 0, b'A', &code()),
            Err(PlanError::ZeroResidue)
        );
    }

    #[test]
    fn a_letter_that_is_not_a_residue_is_named_back() {
        let mol = fwd();
        // `B` and `Z` are ambiguity codes for a pair of residues, not residues,
        // and `J` is neither. A typo is the likely cause, so the letter is in
        // the message.
        for bad in *b"BZJ1" {
            match plan(&mol, &cds(&mol), 2, bad, &code()) {
                Err(PlanError::NotEncodable(got)) => assert_eq!(got, bad),
                other => panic!("`{}` must be refused, got {other:?}", bad as char),
            }
        }
    }

    #[test]
    fn a_lower_case_request_is_the_same_request() {
        let mol = fwd();
        let upper = plan(&mol, &cds(&mol), 2, b'E', &code()).unwrap();
        let lower = plan(&mol, &cds(&mol), 2, b'e', &code()).unwrap();
        assert_eq!(upper, lower);
    }

    // --- the frame, which is where a residue number stops being an offset ---

    #[test]
    fn codon_start_moves_which_bases_a_residue_names() {
        let mut mol = fwd();
        mol.features[0]
            .qualifiers
            .push(("codon_start".into(), Some("2".into())));
        let c = cds(&mol);
        assert_eq!(c.codon_start, 2, "the fixture must really carry it");
        let p = plan(&mol, &c, 1, b'A', &code()).unwrap();
        // Residue 1 of the stated frame is TGA at 12..14, not ATG at 11..13.
        assert_eq!(p.candidates[0].at, [12, 13, 14]);
        assert_eq!(p.candidates[0].from, *b"TGA");
        assert_eq!(p.from, b'*', "frame 2 of this region opens on a stop");
    }

    #[test]
    fn a_start_codon_is_recoded_only_where_the_code_initiates_there() {
        let mol = fwd();
        let c = cds(&mol);
        // Table 11 initiates at GTG and TTG, so swapping ATG for one is a
        // recoding the protein survives...
        let t11 = pl_core::translate::TABLE11;
        let p = plan(&mol, &c, 1, b'M', &t11).unwrap();
        let gtg = p.candidates.iter().find(|x| x.to == *b"GTG").unwrap();
        assert_eq!(gtg.effect, Effect::Synonymous);
        assert!(gtg.delivers(b'M'), "table 11 reads GTG here as Met");

        // ...and under table 1 it is not offered at all, because table 1 does
        // not initiate at GTG. The widening follows the code's own start list
        // rather than a fixed idea of which codons are "alternative starts",
        // so a plan never proposes a change the code is known to reject.
        let p = plan(&mol, &c, 1, b'M', &code()).unwrap();
        assert!(
            !p.candidates.iter().any(|x| x.to == *b"GTG"),
            "table 1 does not start at GTG, so it must not be proposed: {:?}",
            p.candidates
                .iter()
                .map(|x| x.describe())
                .collect::<Vec<_>>()
        );
        // What table 1 does start at is offered, and survives: TTG and CTG are
        // on `STANDARD_STARTS`, so `translate_cds` still reads residue 1 as
        // Met and the protein is unchanged.
        for alt in [*b"TTG", *b"CTG"] {
            let c2 = p
                .candidates
                .iter()
                .find(|x| x.to == alt)
                .unwrap_or_else(|| panic!("table 1 starts at {}", String::from_utf8_lossy(&alt)));
            assert_eq!(c2.effect, Effect::Synonymous, "{}", c2.describe());
            assert!(c2.delivers(b'M'));
        }
    }

    #[test]
    fn changing_the_first_residue_to_anything_else_loses_the_start() {
        // The other half of the start-codon story, and the one a cloner cares
        // about: there is no silent way to put an alanine at residue 1.
        let mol = fwd();
        let p = plan(&mol, &cds(&mol), 1, b'A', &code()).unwrap();
        assert!(!p.candidates.is_empty());
        for c in &p.candidates {
            // Each one really does put an alanine there -- `delivers` is about
            // the residue -- and each one costs the start codon, which is what
            // `effect` is for. The pair is the contract: a caller reading only
            // the first would order a primer for a gene that no longer
            // initiates, and a `delivers` that folded the two together would
            // have to refuse a deliberate knockout for the same reason.
            assert!(c.delivers(b'A'), "{}", c.describe());
            assert_eq!(c.effect, Effect::StartLost, "{}", c.describe());
            assert!(c.effect.is_damaging(), "{}", c.describe());
        }
    }
}
