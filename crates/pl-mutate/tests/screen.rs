//! The screen, against a real plasmid rather than a contrived fixture.
//!
//! A diagnostic site is a statement about a whole molecule — whether the new
//! site is the plasmid's only one — so a 47 bp fixture cannot test it. These
//! run on `prototype/demo-construct.gb`: 3,180 bp, circular, with a 287-residue
//! AmpR, which is the shape of the thing a user actually screens.

use pl_core::translate::TABLE11;
use pl_core::Molecule;
use pl_mutate::screen::{markers, screens};
use pl_sanger::consequence::{cds_of, Cds};

fn demo() -> Molecule {
    let body = std::fs::read("../../prototype/demo-construct.gb")
        .expect("the demo construct is in the tree");
    pl_fileio::load(&body).expect("it parses").0
}

fn ampr(mol: &Molecule) -> Cds {
    let f = mol
        .features
        .iter()
        .find(|f| f.name == "AmpR")
        .expect("the demo construct annotates AmpR");
    cds_of(f, mol.span()).expect("its coordinates read")
}

#[test]
fn a_silent_companion_puts_a_unique_site_next_to_the_edit() {
    // The use this exists for: residue 44 of AmpR is a proline, and asking for
    // an alanine there yields no site by itself. A synonymous recoding of the
    // neighbouring arginine creates an XhoI site that the plasmid does not
    // otherwise carry, so the clones can be screened on a gel.
    let mol = demo();
    let cds = ampr(&mol);
    let plan = pl_mutate::plan(&mol, &cds, 44, b'A', &TABLE11).unwrap();
    let best = plan.candidates.first().expect("alanine is encodable");
    let found = screens(&mol, &cds, best, 5, TABLE11);
    assert!(!found.is_empty(), "residue 44 is screenable");

    let s = &found[0];
    let clean: Vec<String> = s.clean().map(|m| m.describe()).collect();
    assert!(
        clean.iter().any(|d| d.starts_with("XhoI gained")),
        "expected a gained XhoI: {clean:?}"
    );
    let (res, from, to) = s.recoded.expect("a companion recoding");
    assert_eq!(res, 45, "the neighbour, not the edited residue");
    assert_ne!(from, to);
    assert!(
        s.reach <= 15,
        "one oligo has to span both changes: reach {}",
        s.reach
    );
    // Every marker it reports must survive a fresh digest of the same edited
    // sequence — the measurement, not the search, is what is trusted.
    for m in s.clean() {
        assert_eq!(
            m.before,
            0,
            "a gained site was absent before: {}",
            m.describe()
        );
        assert_eq!(m.after, 1, "and is unique after: {}", m.describe());
    }
}

#[test]
fn the_companion_changes_no_protein_anywhere_in_the_molecule() {
    // The condition that makes it silent, and it is about every CDS rather
    // than the edited one. Checked here by re-translating every coding region
    // of the molecule under the primary edit alone and under the pair, and
    // requiring the two readings to be identical.
    let mol = demo();
    let cds = ampr(&mol);
    for residue in [23u64, 44, 51, 120] {
        let Ok(plan) = pl_mutate::plan(&mol, &cds, residue, b'A', &TABLE11) else {
            continue;
        };
        let Some(best) = plan.candidates.first() else {
            continue;
        };
        for s in screens(&mol, &cds, best, 5, TABLE11).iter().take(4) {
            let mut combined = best.edits.clone();
            combined.extend(s.companion.iter().cloned());
            assert!(
                pl_mutate::screen::adds_no_consequence(&mol, &best.edits, &combined, TABLE11),
                "residue {residue}: companion {:?} is not silent",
                s.recoded
            );
        }
    }
}

#[test]
fn an_edit_that_already_moves_a_site_needs_no_companion() {
    // The best case, and it must come first: residue 16's codon overlaps the
    // plasmid's only SspI site, so changing it destroys the site with no extra
    // bases on the oligo at all.
    let mol = demo();
    let cds = ampr(&mol);
    let plan = pl_mutate::plan(&mol, &cds, 16, b'A', &TABLE11).unwrap();
    let best = plan.candidates.first().unwrap();
    let found = screens(&mol, &cds, best, 5, TABLE11);
    let first = found.first().expect("residue 16 is screenable");
    assert!(
        first.companion.is_empty() && first.recoded.is_none(),
        "the free screen must rank first: {:?}",
        first.recoded
    );
    assert_eq!(first.reach, 0, "no extra bases");
    assert!(
        first.clean().any(|m| m.describe().starts_with("SspI lost")),
        "{:?}",
        first.clean().map(|m| m.describe()).collect::<Vec<_>>()
    );
}

#[test]
fn a_site_that_is_not_unique_is_not_called_clean() {
    // The condition a window-local search cannot see. `is_clean` is the whole
    // difference between a screen and a gel that looks the same either way, so
    // it is pinned directly rather than inferred from the ranking.
    // A marker that goes from three cuts to four is a real difference and a
    // useless screen.
    let m = pl_mutate::screen::Marker {
        enzyme: pl_enzymes::by_name("EcoRI").expect("EcoRI is in the table"),
        before: 3,
        after: 4,
        at: Some(10),
    };
    assert!(m.is_gain());
    assert!(!m.is_clean(), "three against four is not a screen");
    let m = pl_mutate::screen::Marker {
        enzyme: pl_enzymes::by_name("EcoRI").unwrap(),
        before: 0,
        after: 1,
        at: Some(10),
    };
    assert!(m.is_clean());
}

#[test]
fn markers_are_measured_by_digesting_and_not_predicted() {
    // A direct check of the measurement: write a recognition site into a
    // molecule that does not carry one and the digest must find it.
    //
    // Which enzyme is chosen by MEASURING the molecule rather than by naming a
    // favourite -- the first guess here was EcoRI, and the demo construct
    // already carries an EcoRI site, so the test asserted its own premise away.
    let mut mol = demo();
    mol.topology = pl_core::Topology::Linear;
    let absent = pl_enzymes::ENZYMES
        .iter()
        .find(|e| {
            e.site.bytes().all(|b| b"ACGT".contains(&b))
                && pl_enzymes::cut_positions(&mol.seq, mol.topology, e).is_empty()
        })
        .expect("some unambiguous enzyme does not cut a 3,180 bp plasmid");

    let mut after = mol.seq.clone();
    let at = 2000;
    after[at..at + absent.site.len()].copy_from_slice(absent.site.as_bytes());
    let ms = markers(&mol, &after);
    let mine: Vec<&pl_mutate::screen::Marker> =
        ms.iter().filter(|m| m.enzyme.name == absent.name).collect();
    assert_eq!(
        mine.len(),
        1,
        "writing {} should gain exactly {}: {:?}",
        absent.site,
        absent.name,
        ms.iter().map(|m| m.describe()).collect::<Vec<_>>()
    );
    assert_eq!((mine[0].before, mine[0].after), (0, 1));
    assert!(mine[0].is_clean());
    assert!(mine[0].is_gain());
}
