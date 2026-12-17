//! Overlapping genes, which is the only place the silence condition bites.
//!
//! A companion recoding is synonymous in the gene it was chosen from **by
//! construction** — the codon came from that gene's own synonymous family — so
//! on a plasmid with one gene per region the filter cannot fail and a test
//! over such a plasmid cannot test it. What the filter is actually for is the
//! second gene covering the same bases in another frame, where a third-position
//! change is a first-position change and almost never synonymous.

use pl_core::translate::TABLE11;
use pl_core::{Feature, Molecule, Segment, Strand, Topology};
use pl_sanger::consequence::{cds_of, Cds};

/// `M K G F P E C D *`, the fixture every other test in this workspace uses.
const CODING: &[u8] = b"ATGAAAGGGTTTCCCGAATGCGATTAA";

/// 400 bp of fixed, non-repetitive filler so a six-base site can be unique.
fn filler(seed: u64, n: usize) -> Vec<u8> {
    let mut x = seed | 1;
    (0..n)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[((x >> 33) % 4) as usize]
        })
        .collect()
}

fn cds_feature(name: &str, reverse: bool) -> Feature {
    Feature {
        kind: "CDS".into(),
        name: name.into(),
        strand: if reverse {
            Strand::Reverse
        } else {
            Strand::Forward
        },
        segments: vec![Segment {
            start: 181,
            end: 207,
            color: None,
            translated: true,
            kind: "CDS".into(),
        }],
        qualifiers: Vec::new(),
    }
}

/// One region, annotated twice: once on each strand. Contrived, and the
/// contrivance is the point — a change synonymous on one strand is read in a
/// different frame and a different direction on the other.
fn overlapping() -> Molecule {
    let seq = [&filler(7, 180)[..], CODING, &filler(99, 193)[..]].concat();
    Molecule {
        seq,
        features: vec![cds_feature("fwd", false), cds_feature("rev", true)],
        topology: Topology::Linear,
        ..Default::default()
    }
}

fn fwd(mol: &Molecule) -> Cds {
    cds_of(&mol.features[0], mol.span()).unwrap()
}

#[test]
fn a_companion_silent_in_its_own_gene_can_be_missense_in_the_overlapping_one() {
    // The predicate, tested where it can fail. A third-position recoding of
    // residue 5 (CCC -> CCA) leaves `fwd`'s protein alone and must not be
    // called silent, because `rev` reads the same base in another frame.
    let mol = overlapping();
    let c = fwd(&mol);
    let plan = pl_mutate::plan(&mol, &c, 5, b'P', &TABLE11).unwrap();
    assert!(plan.is_silent(), "a recoding, not a substitution");
    let any = plan
        .candidates
        .iter()
        .find(|x| x.swaps == 1)
        .expect("proline recodes in one base");

    // Synonymous in `fwd` -- that is what `plan` verified.
    assert_eq!(any.effect, pl_sanger::consequence::Effect::Synonymous);
    assert!(any.delivers(b'P'));

    // And not silent across the molecule, because `rev` covers those bases.
    assert!(
        !pl_mutate::screen::adds_no_consequence(&mol, &[], &any.edits, TABLE11),
        "{} is synonymous in fwd and must still be refused: rev reads it too",
        any.describe()
    );

    // The control that keeps the assertion above from being about the
    // fixture's filler rather than about the overlap: the same predicate on a
    // molecule WITHOUT the second annotation accepts the very same change.
    let mut alone = mol.clone();
    alone.features.truncate(1);
    assert!(
        pl_mutate::screen::adds_no_consequence(&alone, &[], &any.edits, TABLE11),
        "with only fwd annotated the same change is genuinely silent"
    );
}

#[test]
fn no_screen_offered_on_an_overlap_disturbs_the_other_gene() {
    // And the search consults the predicate: every companion it returns must
    // leave BOTH proteins exactly as the primary edit leaves them.
    let mol = overlapping();
    let c = fwd(&mol);
    let mut examined = 0;
    for residue in 2..=8u64 {
        let Ok(plan) = pl_mutate::plan(&mol, &c, residue, b'A', &TABLE11) else {
            continue;
        };
        let Some(best) = plan.candidates.first() else {
            continue;
        };
        for s in pl_mutate::screen::screens(&mol, &c, best, 4, TABLE11) {
            let mut combined = best.edits.clone();
            combined.extend(s.companion.iter().cloned());
            examined += 1;
            assert!(
                pl_mutate::screen::adds_no_consequence(&mol, &best.edits, &combined, TABLE11),
                "residue {residue}: {:?} disturbs the overlapping gene",
                s.recoded
            );
        }
    }
    // Said rather than left as silence: if nothing was examined this test
    // proved nothing, and a later change to the fixture could make that true
    // without anybody noticing.
    assert!(
        examined > 0,
        "the fixture must actually yield screens, or this test is vacuous"
    );
}
