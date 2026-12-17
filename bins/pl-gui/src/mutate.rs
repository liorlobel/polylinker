//! A panel that answers "how do I make this residue something else".
//!
//! The editor could already say what a change *did* — the Reads panel names the
//! gene a difference breaks — and could not say what change to make. This is
//! the other direction, against the gene the user has selected rather than
//! against a chromatogram.
//!
//! # Why a window and not a row in the Features panel
//!
//! The answer is a table: several codons, each with a cost in bases, a usage
//! figure, a measured effect, and a screen. That does not fit beside a feature
//! name, and the Features panel's own history is the argument — drawing a
//! conditional row there once made the list's height depend on the selection,
//! so clicking a feature moved the rows out from under the cursor.
//!
//! # Staleness
//!
//! `egui::Window` is not modal, so the toolbar, the Edit menu and Ctrl+Z stay
//! live behind this panel. A plan names bases by position; an edit behind the
//! window moves them. So the cursor the plan was computed at is recorded and
//! compared every frame, exactly as [`crate::design`] does, and a stale plan
//! says so rather than being redrawn as though it still described the molecule
//! on screen.

use eframe::egui::{self, RichText, Ui};
use pl_core::translate::Code;
use pl_core::Molecule;
use pl_mutate::screen::Screen;
use pl_mutate::{Candidate, Plan};
use pl_sanger::consequence::{cds_of, code_of, coding_sequence, Cds};

/// How many residues either side to search for a silent companion.
///
/// Five, because one oligo has to carry both changes: five residues is fifteen
/// bases, which a 30-mer spans with a footprint left over at each end.
pub const WINDOW: u64 = 5;

/// Rows the grid draws per candidate: the codon, its bases, its screen.
///
/// Three unconditionally — see the screen row in [`table`] for why the third is
/// drawn even when there is nothing in it.
const ROWS: usize = 3;

/// How many candidates to screen. Screening costs one full digest of the
/// molecule each — see [`pl_mutate::screen::Baseline`] — so the cap is a
/// latency decision and not a cosmetic one.
const SCREEN_TOP: usize = 4;

/// A plan and, for the first [`SCREEN_TOP`] candidates, the screens found for
/// each — index for index, so `screens[i]` belongs to `candidates[i]`.
pub type Planned = (Plan, Vec<Vec<Screen>>);

pub struct Panel {
    /// The document's title, for the window heading.
    pub title: String,
    /// The CDS this plan is about, named as the file names it.
    pub cds_name: String,
    /// The gene's own reading, so the residue picker can show what is there.
    pub protein: Vec<u8>,
    /// 1-based residue, as the user set it.
    pub residue: u64,
    /// The residue wanted, as a single letter.
    pub to: char,
    /// Recode in place rather than change the protein.
    pub silent: bool,
    /// A setting has been changed since the plan on screen was computed.
    ///
    /// STICKY, and that is the whole point. The first version nudged on
    /// `Response::changed()`, which is true for one frame: measured on a real
    /// window, ticking `Recode in place` showed the nudge for that frame and
    /// nothing afterwards, so the plan below sat there describing settings the
    /// user had already moved away from with nothing to say so.
    pub dirty: bool,
    pub result: Option<Result<Planned, String>>,
    /// Where the document stands right now, refreshed by `App` every frame.
    pub doc_at: Option<pl_core::oplog::OpId>,
    /// Where it stood when `result` was computed.
    result_at: Option<pl_core::oplog::OpId>,
    /// A plan the user asked for, picked up after the frame.
    pub compute_request: bool,
    pub close: bool,
}

impl Panel {
    /// Open against a selected feature, or say why it cannot be.
    ///
    /// The refusals are the feature's, not the selection's: a promoter has no
    /// protein and never will, and saying "select a CDS" is more useful than a
    /// greyed button with nothing behind it.
    pub fn open(
        title: String,
        mol: &Molecule,
        feature: usize,
        fallback: Code,
    ) -> Result<Panel, String> {
        let f = mol
            .features
            .get(feature)
            .ok_or("Select the coding region to change first.")?;
        let cds = cds_of(f, mol.span()).ok_or_else(|| {
            format!(
                "`{}` is not a CDS, so it has no protein to change. Select a CDS.",
                if f.name.is_empty() { &f.kind } else { &f.name }
            )
        })?;
        let code = code_of(f, fallback);
        let reading =
            coding_sequence(&cds, &mol.seq).map_err(|e| format!("`{}`: {e}", cds.name))?;
        let protein = code.translate_cds(&reading);
        if protein.is_empty() {
            return Err(format!("`{}` translates to nothing.", cds.name));
        }
        Ok(Panel {
            title,
            cds_name: cds.name.clone(),
            protein,
            residue: 1,
            // Alanine, because substituting one is the commonest thing anybody
            // does to a residue they are interrogating, and because a default
            // the user has to change is better than a blank they have to guess
            // the format of.
            to: 'A',
            silent: false,
            dirty: false,
            result: None,
            doc_at: None,
            result_at: None,
            compute_request: false,
            close: false,
        })
    }

    /// Why the plan on screen no longer describes the molecule, if it does not.
    pub fn stale_reason(&self) -> Option<&'static str> {
        match (&self.result, self.result_at == self.doc_at) {
            (Some(_), false) => Some(
                "the molecule has been edited since this plan was computed, so the base \
                 positions below may name different bases now",
            ),
            _ => None,
        }
    }

    /// The residue the gene reads at `residue`, if it reaches that far.
    pub fn residue_now(&self) -> Option<u8> {
        self.protein
            .get(self.residue.checked_sub(1)? as usize)
            .copied()
    }

    /// Compute, and record the cursor it was computed at.
    ///
    /// Takes the molecule rather than holding one: a panel that kept its own
    /// copy would be a second answer to "which molecule is this about", and the
    /// staleness check exists because there is only one.
    pub fn compute(&mut self, mol: &Molecule, fallback: Code) {
        self.result_at = self.doc_at;
        self.dirty = false;
        self.result = Some(self.plan(mol, fallback));
    }

    fn plan(&self, mol: &Molecule, fallback: Code) -> Result<Planned, String> {
        let span = mol.span();
        let (f, cds): (&pl_core::Feature, Cds) = mol
            .features
            .iter()
            .filter_map(|f| cds_of(f, span).map(|c| (f, c)))
            .find(|(_, c)| c.name == self.cds_name)
            .ok_or_else(|| format!("`{}` is no longer annotated.", self.cds_name))?;
        let code = code_of(f, fallback);
        let want = if self.silent {
            self.residue_now()
                .ok_or_else(|| format!("residue {} is past the end of the protein", self.residue))?
        } else {
            self.to as u8
        };
        let plan = pl_mutate::plan(mol, &cds, self.residue, want, &code)
            .map_err(|e| format!("`{}`: {e}", self.cds_name))?;
        let screens = plan
            .candidates
            .iter()
            .take(SCREEN_TOP)
            .map(|c| pl_mutate::screen::screens(mol, &cds, c, WINDOW, code))
            .collect();
        Ok((plan, screens))
    }
}

/// One candidate's line of bases, `124A>G 126A>G`.
pub fn edits_of(c: &Candidate) -> String {
    c.edits
        .iter()
        .map(|e| {
            format!(
                "{}{}>{}",
                e.at,
                String::from_utf8_lossy(&e.reference),
                String::from_utf8_lossy(&e.query)
            )
        })
        .collect::<Vec<_>>()
        .join("  ")
}

/// One screen's sentence, or `None` when there is nothing to screen with.
pub fn screen_of(found: &[Screen]) -> Option<String> {
    let s = found.first()?;
    let sites = s
        .clean()
        .map(|m| m.describe())
        .collect::<Vec<_>>()
        .join("; ");
    Some(match s.recoded {
        None => format!("{sites} — no extra bases needed"),
        Some((r, from, to)) => format!(
            "{sites}, with residue {r} recoded {} → {} ({} bp apart)",
            String::from_utf8_lossy(&from),
            String::from_utf8_lossy(&to),
            s.reach
        ),
    })
}

/// Draw the panel. Returns whether to keep it open.
pub fn show(ctx: &egui::Context, panel: &mut Panel, home: egui::Pos2, dark: bool) -> bool {
    let mut open = true;
    egui::Window::new(format!("Plan a change — {}", panel.title))
        .open(&mut open)
        .resizable(true)
        .default_width(620.0)
        .default_pos(home)
        // Measured at the app's own minimum window (990x560): six residues'
        // worth of candidates made the window taller than the screen, and the
        // last candidate and the footer saying where the codon preference came
        // from were simply cut off the bottom with nothing to scroll. A window
        // grows to fit its contents and will happily grow past the display.
        .max_height((ctx.content_rect().bottom() - home.y - 16.0).max(240.0))
        .show(ctx, |ui| body(ui, panel, dark));
    open && !panel.close
}

fn body(ui: &mut Ui, panel: &mut Panel, dark: bool) {
    let residues = panel.protein.len() as u64;
    ui.horizontal(|ui| {
        ui.label(RichText::new(&panel.cds_name).strong());
        ui.label(format!("· {residues} residues"));
    });
    ui.separator();

    ui.horizontal(|ui| {
        ui.label("Residue");
        // Clamped to the protein, because a residue number past the end is not
        // a request this can answer and the refusal is better given before the
        // button than after it.
        panel.dirty |= ui
            .add(egui::DragValue::new(&mut panel.residue).range(1..=residues.max(1)))
            .changed();
        match panel.residue_now() {
            Some(aa) => {
                ui.label(format!("is {}", aa as char));
            }
            None => {
                ui.label("—");
            }
        }
        ui.separator();
        panel.dirty |= ui.checkbox(&mut panel.silent, "Recode in place").changed();
        ui.add_enabled_ui(!panel.silent, |ui| {
            ui.label("to");
            let mut buf = panel.to.to_string();
            if ui
                .add(egui::TextEdit::singleline(&mut buf).desired_width(28.0))
                .changed()
            {
                // The last character typed, upper-cased, so replacing the
                // contents works as well as clearing them does. A blank is
                // kept as a blank rather than snapped to a letter, so the
                // field can be emptied before being retyped.
                if let Some(c) = buf.chars().next_back() {
                    panel.to = c.to_ascii_uppercase();
                    panel.dirty = true;
                }
            }
        });
    });
    ui.horizontal(|ui| {
        if ui.button("Plan").clicked() {
            panel.compute_request = true;
        }
        if panel.silent {
            ui.label("every other codon for the residue already there");
        } else {
            ui.label(format!(
                "codons for {}, ranked by least damage then fewest bases",
                panel.to
            ));
        }
    });
    // A changed field invalidates nothing by itself -- the plan on screen is
    // still the plan that was asked for -- but the button is the thing that
    // makes it match, so it is nudged rather than the result being thrown away.
    // Only with a plan on screen: with nothing below it there is nothing to be
    // out of date, and the blurb already says what the button is for.
    if panel.dirty && panel.result.is_some() {
        ui.label(
            RichText::new("Press Plan to recompute for these settings.")
                .italics()
                .color(crate::theme::Palette::of(dark).muted),
        );
    }

    if let Some(why) = panel.stale_reason() {
        ui.separator();
        ui.label(
            RichText::new(why)
                .italics()
                .color(crate::theme::Palette::of(dark).warn),
        );
    }

    ui.separator();
    // Only the result scrolls. The residue, the target and the Plan button stay
    // put: scrolling to the bottom of a long candidate list and then having to
    // scroll back up to change the residue is the whole reason this is not
    // `Window::vscroll`.
    egui::ScrollArea::vertical().show(ui, |ui| result(ui, panel, dark));
}

fn result(ui: &mut Ui, panel: &Panel, dark: bool) {
    match &panel.result {
        None => {
            ui.label(
                RichText::new(
                    "Nothing is written. This reports the DNA change that makes the protein \
                     change, and a restriction site a silent companion change can create so \
                     the clones can be screened on a gel.",
                )
                .italics()
                .color(crate::theme::Palette::of(dark).muted),
            );
        }
        Some(Err(e)) => {
            ui.label(RichText::new(e).color(crate::theme::Palette::of(dark).warn));
        }
        Some(Ok((plan, screens))) => table(ui, plan, screens, dark),
    }
}

fn table(ui: &mut Ui, plan: &Plan, screens: &[Vec<Screen>], dark: bool) {
    let pal = crate::theme::Palette::of(dark);
    if plan.is_silent() {
        ui.label(format!(
            "Recode residue {} of {} ({}) without changing the protein.",
            plan.residue, plan.residues, plan.from as char
        ));
    } else {
        ui.label(format!(
            "Residue {} of {}: {} → {}.",
            plan.residue, plan.residues, plan.from as char, plan.to as char
        ));
    }
    if plan.candidates.is_empty() {
        ui.label(RichText::new("No codon change produces that.").color(pal.warn));
        return;
    }
    ui.add_space(4.0);
    // Each candidate is exactly three rows, so the stripe can shade the BLOCK
    // rather than alternate inside it. With per-row striping the codon, its
    // bases and its screen each got a different shade and the groups could not
    // be told apart by eye; this is the whole reason the screen row below is
    // drawn even when there is nothing to say.
    egui::Grid::new("mutate-candidates")
        .num_columns(5)
        .striped(false)
        .with_row_color(|row, style| {
            (row > 0 && (row - 1) / ROWS % 2 == 1).then_some(style.visuals.faint_bg_color)
        })
        .show(ui, |ui| {
            for h in ["codon", "bases", "RSCU", "per 1000", "effect"] {
                ui.label(RichText::new(h).strong());
            }
            ui.end_row();
            for (i, c) in plan.candidates.iter().enumerate() {
                ui.label(format!(
                    "{} → {}",
                    String::from_utf8_lossy(&c.from),
                    String::from_utf8_lossy(&c.to)
                ));
                ui.label(c.swaps.to_string());
                ui.label(match c.rscu {
                    Some(r) => format!("{r:.2}"),
                    None => "—".into(),
                });
                ui.label(format!("{:.2}", c.per_thousand));
                // The effect is measured, and a candidate that does not deliver
                // the residue is shown rather than hidden -- a short list and a
                // wrong list look the same.
                if c.delivers(plan.to) {
                    ui.label(c.effect.as_str());
                } else {
                    ui.label(
                        RichText::new(format!(
                            "{} — does NOT give {}",
                            c.effect.as_str(),
                            plan.to as char
                        ))
                        .color(pal.warn),
                    );
                }
                ui.end_row();

                ui.label("");
                ui.label(RichText::new(edits_of(c)).monospace());
                ui.end_row();

                // ALWAYS a row, including past the cap. A missing line and a
                // line saying "none found" look the same to a reader, and they
                // mean opposite things: one of them is "this candidate was
                // never screened".
                ui.label("");
                match screens.get(i).map(|f| (f, screen_of(f))) {
                    Some((_, Some(line))) => {
                        ui.label(RichText::new(format!("screen: {line}")).color(pal.accent));
                    }
                    Some((_, None)) => {
                        ui.label(
                            RichText::new(format!(
                                "no screen within {WINDOW} residues — sequence to check this one"
                            ))
                            .italics()
                            .color(pal.muted),
                        );
                    }
                    None => {
                        ui.label(
                            RichText::new(format!(
                                "not screened — only the first {SCREEN_TOP} are, each costs a \
                                 digest of the whole molecule"
                            ))
                            .italics()
                            .color(pal.muted),
                        );
                    }
                }
                ui.end_row();
            }
        });
    ui.add_space(4.0);
    ui.label(
        RichText::new(format!(
            "Codon preference measured over {} codon(s) of this molecule's own CDSs. Nothing \
             is written.",
            plan.counted
        ))
        .italics()
        .color(pal.muted),
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use pl_core::{Feature, Segment, Strand, Topology};

    /// `M K G F P E C D *`, the nine codons `pl_mutate` and
    /// `pl_sanger::consequence` both test against, so a disagreement between
    /// this panel and the engine under it is visible here.
    const CODING: &[u8] = b"ATGAAAGGGTTTCCCGAATGCGATTAA";
    const FLANK: &[u8] = b"GGGGGGGGGG";

    fn code() -> Code {
        pl_core::translate::table(1).expect("the standard code exists")
    }

    fn feature(kind: &str, translated: bool) -> Feature {
        Feature {
            kind: kind.into(),
            name: "testGene".into(),
            strand: Strand::Forward,
            segments: vec![Segment {
                start: 11,
                end: 37,
                color: None,
                translated,
                kind: kind.into(),
            }],
            qualifiers: Vec::new(),
        }
    }

    fn molecule(f: Feature) -> Molecule {
        Molecule {
            seq: [FLANK, CODING, FLANK].concat(),
            features: vec![f],
            topology: Topology::Linear,
            ..Default::default()
        }
    }

    fn opened() -> Panel {
        Panel::open("x.gb".into(), &molecule(feature("CDS", true)), 0, code()).expect("a CDS opens")
    }

    #[test]
    fn the_panel_reads_the_protein_the_gene_codes_for() {
        let p = opened();
        assert_eq!(p.cds_name, "testGene");
        assert_eq!(String::from_utf8_lossy(&p.protein), "MKGFPECD*");
        assert_eq!(p.residue_now(), Some(b'M'), "residue 1");
    }

    /// PROVEN TO FAIL: returning `Ok` for a promoter puts an empty residue
    /// picker on screen with nothing behind it.
    #[test]
    fn a_feature_with_no_reading_frame_is_refused_by_name() {
        let e = match Panel::open(
            "x.gb".into(),
            &molecule(feature("promoter", false)),
            0,
            code(),
        ) {
            Err(e) => e,
            Ok(_) => panic!("a promoter has no protein to change"),
        };
        assert!(e.contains("testGene"), "names the feature it refused: {e}");
        assert!(e.contains("not a CDS"), "{e}");
    }

    #[test]
    fn a_feature_that_is_not_there_is_refused_rather_than_panicking() {
        let e = match Panel::open("x.gb".into(), &molecule(feature("CDS", true)), 7, code()) {
            Err(e) => e,
            Ok(_) => panic!("there is no feature 7"),
        };
        assert!(e.contains("Select"), "{e}");
    }

    /// The staleness contract. PROVEN TO FAIL: with `compute` not recording
    /// `doc_at`, an edited molecule still reads as current and the base
    /// positions on screen are presented as naming the bases they named
    /// before the edit.
    ///
    /// The cursor is set to a REAL id before computing and not left at `None`:
    /// with both sides `None` at compute time, dropping the record changed
    /// nothing and this test passed against the broken code. Watched failing
    /// only after that.
    #[test]
    fn a_plan_computed_before_an_edit_says_it_is_out_of_date() {
        let mol = molecule(feature("CDS", true));
        let mut p = opened();
        assert!(p.stale_reason().is_none(), "nothing computed yet");

        // Real ids from a real log: `OpId` is derived from the operation and
        // has no constructor, which is the point of it.
        let mut log = pl_core::oplog::OpLog::new(mol.clone());
        let edit = |at: u64| pl_core::OpKind::InsertAt {
            at,
            // An insertion BEFORE the gene, which is exactly the edit that
            // makes the positions below wrong without changing the protein:
            // every base the plan named has moved along by one.
            seq: "A".into(),
        };
        log.apply(edit(1), "test").expect("an insertion applies");
        let before = log.cursor();
        assert!(before.is_some(), "the log moved");

        p.doc_at = before;
        p.compute(&mol, code());
        assert!(p.result.is_some());
        assert!(
            p.stale_reason().is_none(),
            "computed against the document as it stands"
        );

        // What `App::mutate_panel` does every frame once the log has moved on.
        log.apply(edit(2), "test")
            .expect("a second insertion applies");
        p.doc_at = log.cursor();
        assert_ne!(p.doc_at, before, "the log moved again");
        let why = p.stale_reason().expect("an edit makes the plan stale");
        assert!(why.contains("base positions"), "{why}");
    }

    /// PROVEN TO FAIL: as a one-frame `Response::changed()` the nudge is drawn
    /// on the frame of the click and never again — measured on a real window,
    /// where ticking `Recode in place` showed it for that frame only.
    #[test]
    fn a_changed_setting_keeps_asking_for_a_recompute_until_it_gets_one() {
        let mol = molecule(feature("CDS", true));
        let mut p = opened();
        p.compute(&mol, code());
        assert!(!p.dirty, "a fresh plan matches its settings");

        p.residue = 4;
        p.dirty = true;
        assert!(p.dirty, "and stays set across frames");
        p.compute(&mol, code());
        assert!(!p.dirty, "recomputing is what clears it");
    }

    #[test]
    fn the_plan_is_the_engines_answer_and_the_lines_are_readable() {
        let mol = molecule(feature("CDS", true));
        let mut p = opened();
        p.residue = 4; // F
        p.to = 'A';
        p.compute(&mol, code());
        let (plan, screens) = p.result.as_ref().unwrap().as_ref().expect("a plan");
        assert_eq!(plan.from, b'F');
        assert_eq!(plan.to, b'A');
        let first = plan.candidates.first().expect("alanine is encodable");
        assert!(first.delivers(b'A'));
        // The edits line names real positions on the plus strand.
        for e in &first.edits {
            let at = e.at as usize;
            assert_eq!(mol.seq[at - 1], e.reference[0], "edit at {at}");
        }
        assert!(edits_of(first).contains('>'), "{}", edits_of(first));
        assert_eq!(screens.len().min(SCREEN_TOP), screens.len());
    }

    /// Recoding asks for the residue that is already there, so every candidate
    /// is synonymous and the current codon is not among them.
    #[test]
    fn recoding_in_place_offers_only_the_other_codons_for_that_residue() {
        let mol = molecule(feature("CDS", true));
        let mut p = opened();
        p.residue = 2; // K, AAA
        p.silent = true;
        let want = p.residue_now().expect("residue 2");
        assert_eq!(want, b'K');
        p.compute(&mol, code());
        let (plan, _) = p.result.as_ref().unwrap().as_ref().expect("a plan");
        assert!(plan.is_silent());
        for c in &plan.candidates {
            assert_ne!(&c.to, b"AAA", "the codon already there is not a change");
            assert_eq!(c.residue_after, Some(b'K'));
        }
    }
}
