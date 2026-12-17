//! What a difference *does*.
//!
//! [`compare`](crate::compare) answers where a read differs from a reference,
//! one alignment column at a time. That is the right granularity for a
//! chromatogram — each position has its own trace to go and look at — and the
//! wrong granularity for a person deciding whether a clone is usable. Two
//! things are missing from a column list, and this module adds both.
//!
//! # A thirty-base deletion is one thing that happened
//!
//! The aligner emits thirty `Deletion` columns for it, and printing thirty
//! lines does not merely waste space: it misrepresents the evidence, because
//! "thirty differences" and "one difference, thirty bases long" are different
//! claims about a clone. [`merge`] collapses runs of adjacent columns of the
//! same kind into one [`Change`], across the origin of a circular molecule as
//! well as inside it.
//!
//! # A base is not a consequence
//!
//! `1432 C>T` is not an answer to *did my clone work?*. The answer is whether
//! the protein survives, and that depends on where the base falls, which
//! strand the gene is on, and whether the genetic code cares. A silent change
//! and a premature stop look identical in a column list and could not matter
//! more differently.
//!
//! [`consequence`] answers it the only way that is reliable across every shape
//! of change at once — **apply the change, re-extract the coding sequence,
//! re-translate, and compare the two proteins**. No codon arithmetic is done
//! by hand here. That matters because hand-rolled codon arithmetic is where
//! this goes wrong: a substitution spanning a codon boundary changes two
//! residues, an indel at a splice junction is not contiguous in the transcript,
//! and a change on a reverse-strand gene is complemented *and* read from the
//! other end. Extracting and re-translating gets all three right for free,
//! because all the strand and splicing logic lives in one place
//! ([`coding_sequence`]) and is exercised by the unchanged sequence too.
//!
//! # The insertion-at-the-boundary trap
//!
//! Bases inserted immediately before a start codon change the ribosome binding
//! site, not the protein. Counting them as coding would lengthen the CDS and
//! report a **frameshift in a gene that is intact** — wrong, and wrong in the
//! direction that makes a usable clone look ruined. An insertion is treated as
//! coding only when coding bases lie on *both* sides of it; see
//! [`apply`]'s notes.

use crate::{Confidence, Discrepancy, Op};
use pl_core::translate::Code;

/// A run of adjacent differences of one kind, merged into one finding.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Change {
    /// [`Op::Mismatch`], [`Op::Insertion`] or [`Op::Deletion`]. Never
    /// [`Op::Match`].
    pub kind: Op,
    /// 1-based on the reference's plus strand.
    ///
    /// For an insertion this is the reference base the new bases come
    /// **before**, which is the only position an insertion has.
    pub at: u64,
    /// The reference's bases over this run. Empty for an insertion.
    pub reference: Vec<u8>,
    /// The query's bases over this run. Empty for a deletion.
    pub query: Vec<u8>,
    /// How much of the run can be believed.
    ///
    /// The **most** confident column in the run, with
    /// [`Confidence::Unknown`] ranked above [`Confidence::Low`]. Evidence for
    /// one event accumulates: a thirty-base deletion whose columns are
    /// twenty-nine high-quality and one poor is a deletion, and summarising it
    /// by its worst column would invite dismissing it. The ranking of
    /// `Unknown` above `Low` matches [`Report::clean`](crate::Report::clean) —
    /// no quality values is not grounds for dismissal.
    pub confidence: Confidence,
}

impl Change {
    /// How many bases the reference gains (positive) or loses (negative).
    pub fn length_change(&self) -> i64 {
        self.query.len() as i64 - self.reference.len() as i64
    }

    /// How many reference bases this run covers. Zero for an insertion.
    pub fn span(&self) -> u64 {
        self.reference.len() as u64
    }
}

/// Rank for the summary in [`Change::confidence`]; higher wins.
fn believability(c: Confidence) -> u8 {
    match c {
        Confidence::High => 2,
        Confidence::Unknown => 1,
        Confidence::Low => 0,
    }
}

/// Collapse runs of adjacent columns into one [`Change`] each.
///
/// `reference_len` is needed because a run can cross the origin of a circular
/// molecule, where [`Discrepancy::ref_pos`] wraps back to 1 and two adjacent
/// bases are not adjacent numbers.
///
/// Input is expected in reference order, which is what
/// [`Report::discrepancies`](crate::Report::discrepancies) gives.
pub fn merge(discrepancies: &[Discrepancy], reference_len: u64) -> Vec<Change> {
    let n = reference_len.max(1);
    let mut out: Vec<Change> = Vec::new();
    for d in discrepancies {
        if d.kind == Op::Match {
            continue;
        }
        let continues = out.last().is_some_and(|last| {
            last.kind == d.kind
                && match d.kind {
                    // A run over the reference continues at the next base,
                    // counting round the origin.
                    Op::Mismatch | Op::Deletion => {
                        (last.at - 1 + last.reference.len() as u64) % n == d.ref_pos - 1
                    }
                    // Every base of one insertion sits before the same
                    // reference base, so a run of them shares one position.
                    Op::Insertion => last.at == d.ref_pos,
                    Op::Match => false,
                }
        });
        if continues {
            let last = out.last_mut().expect("`continues` proved it is there");
            if d.ref_base != b'-' {
                last.reference.push(d.ref_base);
            }
            if d.read_base != b'-' {
                last.query.push(d.read_base);
            }
            if believability(d.confidence) > believability(last.confidence) {
                last.confidence = d.confidence;
            }
            continue;
        }
        out.push(Change {
            kind: d.kind,
            at: d.ref_pos,
            reference: if d.ref_base == b'-' {
                Vec::new()
            } else {
                vec![d.ref_base]
            },
            query: if d.read_base == b'-' {
                Vec::new()
            } else {
                vec![d.read_base]
            },
            confidence: d.confidence,
        });
    }
    out
}

/// A protein-coding region of the reference.
///
/// Spans are **1-based inclusive on the plus strand, in the order they
/// splice**, which is how GenBank writes a `join(...)` and how
/// [`pl_core::Feature::segments`] stores one. A region crossing the origin of a
/// circular molecule is two spans, the way `genbank::write` emits it.
///
/// `reverse` is `complement(...)`: the coding sequence is the reverse
/// complement of the spans concatenated in the given order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Cds {
    pub name: String,
    pub spans: Vec<(u64, u64)>,
    pub reverse: bool,
    /// GenBank `/codon_start`: which base of the region the first codon
    /// begins at, 1, 2 or 3. Anything else is read as 1.
    ///
    /// Present because it is the difference between a protein and a
    /// frameshifted reading of one, and real files carry it: a CDS whose 5'
    /// end was truncated by a cloning boundary is annotated `/codon_start=2`
    /// or `3` precisely so a reader does not translate it in the wrong frame.
    /// Honouring it is one subtraction here and a guaranteed wrong answer
    /// everywhere if it is skipped.
    pub codon_start: u8,
}

impl Cds {
    /// A region in frame 0, which is what `/codon_start` defaults to when a
    /// file omits it.
    pub fn new(name: impl Into<String>, spans: Vec<(u64, u64)>, reverse: bool) -> Self {
        Cds {
            name: name.into(),
            spans,
            reverse,
            codon_start: 1,
        }
    }
}

/// What a change does to a protein.
///
/// One label per coding region, the most severe that applies — the proteins
/// themselves are on [`Consequence`] for anything finer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Effect {
    /// The protein is byte-for-byte what it was.
    Synonymous,
    /// Residues substituted, length unchanged.
    Missense,
    /// Whole codons gained or lost; the reading frame survives.
    InFrame,
    /// The terminal stop is gone, so translation runs past the annotation.
    StopLost,
    /// A stop appears where the protein used to continue.
    Nonsense,
    /// The coding length changed by something indivisible by three.
    Frameshift,
    /// The initiator codon is no longer one, so nothing starts here at all.
    StartLost,
}

impl Effect {
    /// A short phrase for a report.
    pub fn as_str(self) -> &'static str {
        match self {
            Effect::Synonymous => "synonymous",
            Effect::Missense => "missense",
            Effect::InFrame => "in-frame indel",
            Effect::StopLost => "stop lost",
            Effect::Nonsense => "premature stop",
            Effect::Frameshift => "frameshift",
            Effect::StartLost => "start lost",
        }
    }

    /// Is this a change a cloner has to act on?
    ///
    /// Everything but [`Effect::Synonymous`] — including
    /// [`Effect::Missense`], because whether one substituted residue matters
    /// is a question about the protein, not about the sequence, and this
    /// module is in no position to answer it.
    pub fn is_damaging(self) -> bool {
        self != Effect::Synonymous
    }
}

/// The effect on one coding region, with the evidence for it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Consequence {
    /// The coding region's name, copied from [`Cds::name`].
    pub cds: String,
    pub effect: Effect,
    /// The protein the reference encodes, stops written `*`.
    pub before: Vec<u8>,
    /// The protein the query encodes, over the same annotated span.
    ///
    /// For [`Effect::StopLost`] this stops at the end of the annotation
    /// rather than reading on into whatever follows: how far the ribosome
    /// actually runs depends on sequence outside the region that was
    /// annotated, and inventing it would be a guess presented as a reading.
    pub after: Vec<u8>,
    /// 1-based residue of the first difference between the two. `None` only
    /// when they are identical.
    pub first_changed: Option<u64>,
    /// Change in coding length, in bases.
    pub bases: i64,
}

impl Consequence {
    /// One sentence, as every surface prints it.
    ///
    /// Here and not in each front end because the CLI, the MCP server and the
    /// GUI all answer the same question about the same pair of sequences, and a
    /// reader checking one against another has no way to tell which of them
    /// phrased it differently on purpose.
    ///
    /// The residues are named only for a change that does not move the frame.
    /// After an indel every residue downstream differs, so `E → K` there would
    /// name one arbitrary pair out of hundreds and read as the whole finding.
    pub fn describe(&self) -> String {
        let mut s = self.effect.as_str().to_string();
        if let Some(r) = self.first_changed {
            s.push_str(&format!(" at residue {r} of {}", self.before.len()));
            if self.bases == 0 {
                let i = (r - 1) as usize;
                if let (Some(&a), Some(&b)) = (self.before.get(i), self.after.get(i)) {
                    if a != b {
                        s.push_str(&format!(": {} → {}", a as char, b as char));
                    }
                }
            }
        }
        if self.bases != 0 {
            s.push_str(&format!(" ({:+} bp)", self.bases));
        }
        s
    }
}

/// Why there is no [`Consequence`].
///
/// Three reasons, kept apart, because "this gene is fine" and "this annotation
/// does not fit this molecule" are not the same news.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoConsequence {
    /// No change falls inside this coding region. The gene is untouched.
    Untouched,
    /// The annotation names bases the molecule does not have.
    ///
    /// Reported rather than clamped: a truncated span shifts the reading
    /// frame, so clamping would answer with a protein that nothing encodes.
    OutOfRange,
    /// Fewer than three coding bases, so there is no codon to read.
    TooShort,
}

impl std::fmt::Display for NoConsequence {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            NoConsequence::Untouched => write!(f, "no difference falls in this coding region"),
            NoConsequence::OutOfRange => {
                write!(f, "the annotation names bases this molecule does not have")
            }
            NoConsequence::TooShort => write!(f, "too short to hold a codon"),
        }
    }
}

/// The region's bases on the plus strand, with the 1-based position each came
/// from, before any orientation or `/codon_start` trim.
///
/// Split out so that the reference reading and the variant reading cannot
/// drift apart: both go through this and then through [`orient`].
fn plus_strand(cds: &Cds, reference: &[u8]) -> Result<(Vec<u8>, Vec<u64>), NoConsequence> {
    let mut bases = Vec::new();
    let mut origins = Vec::new();
    for &(s, e) in &cds.spans {
        if s == 0 || e < s || e as usize > reference.len() {
            return Err(NoConsequence::OutOfRange);
        }
        for p in s..=e {
            bases.push(reference[(p - 1) as usize]);
            origins.push(p);
        }
    }
    Ok((bases, origins))
}

/// Which of `len` plus-strand slots are read, and in what order: reversed for
/// a minus-strand gene, then trimmed by `/codon_start`.
///
/// The order is load-bearing. `/codon_start` counts from the gene's own 5'
/// end, which for a minus-strand gene is the *highest* plus-strand coordinate,
/// so trimming before flipping would drop the wrong end — the end nearest the
/// stop codon — and leave the reading frame exactly as wrong as doing nothing.
///
/// Separate from [`orient`] because the same order has to be applied to two
/// different things: the bases, which are also complemented, and the
/// coordinates they came from, which are not. Deriving the second from a copy
/// of this rule is how [`codon_positions`] would come to name a codon the
/// translation never read.
fn reading_order(len: usize, reverse: bool, codon_start: u8) -> impl Iterator<Item = usize> {
    // NOT `clamp(1, 3)`: that reads a malformed `/codon_start=4` as 3 and
    // shifts the frame by two bases, which is a wrong protein rather than a
    // refused one. An unreadable value falls back to the frame the file would
    // have had if it had said nothing.
    let skip = match codon_start {
        2 => 1,
        3 => 2,
        _ => 0,
    };
    let fwd = !reverse;
    (0..len)
        .map(move |i| if fwd { i } else { len - 1 - i })
        .skip(skip)
}

/// Turn plus-strand bases into the sequence that is translated: flipped for a
/// minus-strand gene, then trimmed by `/codon_start`.
fn orient(bases: &[u8], reverse: bool, codon_start: u8) -> Vec<u8> {
    reading_order(bases.len(), reverse, codon_start)
        .map(|i| {
            let b = bases[i];
            if reverse {
                // One base at a time, so this agrees with
                // `reverse_complement` over the whole slice by construction —
                // including on the ambiguity codes, which a hand-written
                // complement is where it goes wrong.
                pl_core::reverse_complement(&[b])[0]
            } else {
                b
            }
        })
        .collect()
}

/// The plus-strand positions of each codon the translation reads, in
/// translation order, 1-based.
///
/// This is the inverse of the question [`consequence`] answers. That one takes
/// a change and reports the residue it lands on; this one takes a residue and
/// reports the bases that would have to change to alter it — which is what a
/// mutagenesis plan is built from, and what makes "residue 45" a statement
/// about three specific bases of a specific molecule rather than an offset
/// whose strand and `/codon_start` a caller is trusted to have re-derived
/// correctly.
///
/// Trailing bases that do not fill a codon are not reported, for the same
/// reason [`Code::translate_cds`] does not translate them.
pub fn codon_positions(cds: &Cds, reference: &[u8]) -> Result<Vec<[u64; 3]>, NoConsequence> {
    let (_, origins) = plus_strand(cds, reference)?;
    let read: Vec<u64> = reading_order(origins.len(), cds.reverse, cds.codon_start)
        .map(|i| origins[i])
        .collect();
    if read.len() < 3 {
        return Err(NoConsequence::TooShort);
    }
    // A plain loop rather than `chunks_exact` (which clippy refuses at a
    // constant size) or `as_chunks` (whose stabilisation this tree's MSRV
    // would have to be checked against, and the floor is a decision about
    // whose machine can still build Polylinker).
    let mut out = Vec::with_capacity(read.len() / 3);
    let mut i = 0;
    while i + 3 <= read.len() {
        out.push([read[i], read[i + 1], read[i + 2]]);
        i += 3;
    }
    Ok(out)
}

/// The protein-coding bases of `cds`, 5'→3' as translated.
///
/// Public because "show me what this annotation says it encodes" is a
/// reasonable question on its own, and because every consequence below is
/// computed by comparing two of these.
pub fn coding_sequence(cds: &Cds, reference: &[u8]) -> Result<Vec<u8>, NoConsequence> {
    let (bases, _) = plus_strand(cds, reference)?;
    let out = orient(&bases, cds.reverse, cds.codon_start);
    if out.len() < 3 {
        return Err(NoConsequence::TooShort);
    }
    Ok(out)
}

/// Does `at` fall within the `len` reference bases starting at `start`,
/// counting round the origin?
fn covers(start: u64, len: u64, at: u64, n: u64) -> Option<usize> {
    if len == 0 {
        return None;
    }
    let offset = (at + n - start) % n;
    (offset < len).then_some(offset as usize)
}

/// Apply `changes`, returning the variant coding sequence 5'→3' and whether
/// any change reached inside the region at all.
///
/// The flag is returned from here rather than computed beside it because
/// "which changes count as coding" would then exist twice, and two
/// implementations of one rule is how a region ends up both untouched and
/// altered in the same report.
///
/// # Which changes count as coding
///
/// A substitution or deletion counts for each of its reference bases the
/// region contains, so a run straddling the boundary is applied to the part
/// inside and no further.
///
/// An insertion counts only when the region holds a base on **both** sides of
/// it. In plus-strand order that is every position but the first, and it is
/// correct on both strands: the position past the region's last base is never
/// one of its own positions, so that boundary excludes itself. The rule
/// matters because bases inserted immediately outside a gene are in the
/// untranslated region beside it, and counting them would lengthen the CDS and
/// report a **frameshift in an intact gene** — wrong in the direction that
/// makes a usable clone look ruined.
fn apply(
    cds: &Cds,
    reference: &[u8],
    changes: &[Change],
    n: u64,
) -> Result<(Vec<u8>, bool), NoConsequence> {
    // Built on the plus strand and flipped once at the end. That ordering is
    // the correctness argument: changes arrive in plus-strand coordinates
    // carrying plus-strand bases, and the end is the only point at which the
    // two can be combined without hand-converting either. It is also what
    // makes an insertion land on the correct side of its reference base for a
    // minus-strand gene, where "before" on the plus strand is "after" on the
    // gene.
    let (plus, origins) = plus_strand(cds, reference)?;
    let mut out = Vec::with_capacity(plus.len());
    let mut touched = false;
    for (i, (&base, &o)) in plus.iter().zip(origins.iter()).enumerate() {
        if i > 0 {
            for c in changes
                .iter()
                .filter(|c| c.kind == Op::Insertion && c.at == o && !c.query.is_empty())
            {
                out.extend_from_slice(&c.query);
                touched = true;
            }
        }
        let hit = changes.iter().find_map(|c| match c.kind {
            Op::Mismatch | Op::Deletion => {
                covers(c.at, c.span(), o, n).map(|k| (c.kind, c.query.get(k).copied()))
            }
            _ => None,
        });
        match hit {
            Some((Op::Deletion, _)) => touched = true,
            Some((_, Some(b))) => {
                out.push(b);
                touched = true;
            }
            // A substitution whose query run is shorter than its reference run
            // cannot come from `merge`. The base is kept rather than dropped,
            // so a hand-built change can never silently shorten a gene.
            Some((_, None)) => out.push(base),
            None => out.push(base),
        }
    }

    let out = orient(&out, cds.reverse, cds.codon_start);
    if out.len() < 3 {
        return Err(NoConsequence::TooShort);
    }
    Ok((out, touched))
}

/// What `changes` do to `cds`.
///
/// `reference_len` is the molecule's length, used to read spans and changes
/// that cross the origin; pass `reference.len()` for a linear molecule.
///
/// Pass one change to label that change, or every change in the region to see
/// what the gene actually produces. Both are useful and they are not the same
/// number: two compensating indels are each a frameshift and together are not.
pub fn consequence(
    cds: &Cds,
    reference: &[u8],
    changes: &[Change],
    reference_len: u64,
    code: &Code,
) -> Result<Consequence, NoConsequence> {
    let n = reference_len.max(1);
    let reading = coding_sequence(cds, reference)?;
    let (variant, touched) = apply(cds, reference, changes, n)?;
    if !touched {
        return Err(NoConsequence::Untouched);
    }

    let before = code.translate_cds(&reading);
    let after = code.translate_cds(&variant);
    let bases = variant.len() as i64 - reading.len() as i64;

    let first_changed = before
        .iter()
        .zip(after.iter())
        .position(|(a, b)| a != b)
        .or(if before.len() == after.len() {
            None
        } else {
            Some(before.len().min(after.len()))
        })
        .map(|i| i as u64 + 1);

    // Most severe label first. The order is the order of the `Effect`
    // variants, and the reason each outranks the next is in its own doc.
    let effect = if before == after {
        Effect::Synonymous
    } else if reading.len() >= 3
        && code.is_start(&reading[..3])
        && !(variant.len() >= 3 && code.is_start(&variant[..3]))
    {
        // Nothing initiates here any more, so the rest of the reading is
        // hypothetical -- this outranks even a frameshift further along.
        Effect::StartLost
    } else if bases % 3 != 0 {
        Effect::Frameshift
    } else if after
        .iter()
        .take(after.len().saturating_sub(1))
        .any(|&c| c == b'*')
        && !before
            .iter()
            .take(before.len().saturating_sub(1))
            .any(|&c| c == b'*')
    {
        Effect::Nonsense
    } else if before.last() == Some(&b'*') && after.last() != Some(&b'*') {
        Effect::StopLost
    } else if bases != 0 {
        Effect::InFrame
    } else {
        Effect::Missense
    };

    Ok(Consequence {
        cds: cds.name.clone(),
        effect,
        before,
        after,
        first_changed,
        bases,
    })
}

/// One coding region of a molecule, read off a [`pl_core::Feature`].
///
/// `None` for anything that is not a CDS, and for segments naming base 0 or a
/// base past `span` — which no reader in this tree produces and a hostile file
/// can.
///
/// The one shape conversion is the origin-crossing segment. GenBank spells
/// such a span as a two-part `join(2677..2686,1..7)`, which needs nothing,
/// while SnapGene stores it as a single inverted `2677..7` and
/// [`pl_core::Molecule::rotate`] manufactures that shape from either — see
/// `Feature::extent`. Splitting it here is what makes a gene across the origin
/// read as one transcript instead of as an out-of-range annotation.
pub fn cds_of(f: &pl_core::Feature, span: u64) -> Option<Cds> {
    if !f.kind.eq_ignore_ascii_case("CDS") {
        return None;
    }
    let mut spans: Vec<(u64, u64)> = Vec::new();
    for s in &f.segments {
        if s.start == 0 || s.start > span || s.end > span {
            return None;
        }
        if s.end < s.start {
            spans.push((s.start, span));
            spans.push((1, s.end));
        } else {
            spans.push((s.start, s.end));
        }
    }
    if spans.is_empty() {
        return None;
    }
    Some(Cds {
        name: if f.name.is_empty() {
            f.kind.clone()
        } else {
            f.name.clone()
        },
        spans,
        reverse: f.strand.is_reverse(),
        // A file that says nothing means frame 0, which is GenBank's own
        // default for an omitted `/codon_start`.
        codon_start: f
            .qualifier("codon_start")
            .and_then(|v| v.trim().parse().ok())
            .unwrap_or(1),
    })
}

/// What every annotated CDS of `mol` encodes, one entry each, 5'→3' as
/// translated, with a count of the CDS features whose coordinates could not be
/// read.
///
/// # Why this is not three loops
///
/// Codon usage, GC3 and anything else summed over a plasmid's coding sequence
/// needs exactly this list, and it was being rebuilt at each call site from
/// `Feature::extent` + `Molecule::subseq` + `reverse_complement`. That
/// open-coded form gets the strand right and `/codon_start` wrong, which is a
/// third of the codons of a truncated marker counted one base out of frame — a
/// plausible table rather than an obviously broken one, and so the kind of
/// wrongness that survives review. Going through [`coding_sequence`] means the
/// frame is read from the file by the same code that reads it for
/// [`consequence`], and a CDS too short to hold a codon drops out instead of
/// contributing a fragment.
///
/// Each CDS stays its own entry. Concatenating them first would let one ragged
/// annotation shift the frame of every CDS after it, which is the failure that
/// produces a plausible table of nonsense.
pub fn coding_parts(mol: &pl_core::Molecule) -> (Vec<Vec<u8>>, usize) {
    let span = mol.span();
    let mut parts = Vec::new();
    let mut unreadable = 0usize;
    for f in &mol.features {
        if !f.kind.eq_ignore_ascii_case("CDS") {
            continue;
        }
        match cds_of(f, span).map(|c| coding_sequence(&c, &mol.seq)) {
            Some(Ok(bases)) => parts.push(bases),
            // Both arms are a CDS this could not read: `None` is coordinates
            // outside the molecule, `Err` is a region too short or out of
            // range. Counted rather than skipped, because a table over four of
            // five CDSs and a table over five look identical.
            Some(Err(_)) | None => unreadable += 1,
        }
    }
    (parts, unreadable)
}

/// The genetic code a feature is read with: its own `/transl_table` when it
/// carries one, else `fallback`.
///
/// Per feature and not per file, because a feature's own table overrides the
/// document's and both readers in this tree parse the qualifier. It is the
/// difference between a stop codon and a tryptophan in a mitochondrial insert.
pub fn code_of(f: &pl_core::Feature, fallback: Code) -> Code {
    f.qualifier("transl_table")
        .and_then(|v| v.trim().parse().ok())
        .and_then(pl_core::translate::table)
        .unwrap_or(fallback)
}

/// Every coding region of `mol` that `changes` alters, with its effect.
///
/// Regions nothing touches are left out, so an empty answer means the proteins
/// came through — not that nothing was looked at.
///
/// Lives here rather than in each front end so that the CLI, the MCP server
/// and the GUI cannot reach different conclusions about one pair of sequences.
pub fn effects(mol: &pl_core::Molecule, changes: &[Change], fallback: Code) -> Vec<Consequence> {
    let n = mol.seq.len() as u64;
    mol.features
        .iter()
        .filter_map(|f| {
            let cds = cds_of(f, n)?;
            let code = code_of(f, fallback);
            consequence(&cds, &mol.seq, changes, n, &code).ok()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn d(kind: Op, ref_pos: u64, ref_base: u8, read_base: u8) -> Discrepancy {
        Discrepancy {
            ref_pos,
            read_pos: ref_pos,
            kind,
            ref_base,
            read_base,
            quality: None,
            confidence: Confidence::Unknown,
        }
    }

    // --- merging ------------------------------------------------------

    #[test]
    fn adjacent_mismatches_merge_and_separated_ones_do_not() {
        let got = merge(
            &[
                d(Op::Mismatch, 100, b'A', b'G'),
                d(Op::Mismatch, 101, b'C', b'T'),
                d(Op::Mismatch, 150, b'G', b'A'),
            ],
            1000,
        );
        assert_eq!(got.len(), 2, "{got:#?}");
        assert_eq!(got[0].at, 100);
        assert_eq!(got[0].reference, b"AC");
        assert_eq!(got[0].query, b"GT");
        assert_eq!(got[1].at, 150);
    }

    /// The claim this module exists to stop being wrong: one deletion is one
    /// finding.
    #[test]
    fn a_thirty_base_deletion_is_one_change_not_thirty() {
        let ds: Vec<Discrepancy> = (200..230).map(|p| d(Op::Deletion, p, b'A', b'-')).collect();
        let got = merge(&ds, 1000);
        assert_eq!(got.len(), 1, "{got:#?}");
        assert_eq!(got[0].at, 200);
        assert_eq!(got[0].reference.len(), 30);
        assert!(got[0].query.is_empty());
        assert_eq!(got[0].length_change(), -30);
        assert_eq!(got[0].span(), 30);
    }

    #[test]
    fn inserted_bases_at_one_position_merge_into_one_insertion() {
        let ds: Vec<Discrepancy> = b"GGGG"
            .iter()
            .map(|&b| d(Op::Insertion, 300, b'-', b))
            .collect();
        let got = merge(&ds, 1000);
        assert_eq!(got.len(), 1, "{got:#?}");
        assert_eq!(got[0].kind, Op::Insertion);
        assert_eq!(got[0].at, 300);
        assert!(got[0].reference.is_empty());
        assert_eq!(got[0].query, b"GGGG");
        assert_eq!(got[0].length_change(), 4);
    }

    #[test]
    fn a_mismatch_run_does_not_absorb_the_deletion_after_it() {
        let got = merge(
            &[
                d(Op::Mismatch, 10, b'A', b'G'),
                d(Op::Deletion, 11, b'C', b'-'),
            ],
            1000,
        );
        assert_eq!(got.len(), 2, "different kinds never merge: {got:#?}");
        assert_eq!(got[0].kind, Op::Mismatch);
        assert_eq!(got[1].kind, Op::Deletion);
    }

    /// A run that crosses the origin of a circular molecule is still one run,
    /// even though `1000` and `1` are not adjacent numbers.
    #[test]
    fn a_run_across_the_origin_is_one_change() {
        let got = merge(
            &[
                d(Op::Deletion, 999, b'A', b'-'),
                d(Op::Deletion, 1000, b'C', b'-'),
                d(Op::Deletion, 1, b'G', b'-'),
                d(Op::Deletion, 2, b'T', b'-'),
            ],
            1000,
        );
        assert_eq!(got.len(), 1, "{got:#?}");
        assert_eq!(got[0].at, 999);
        assert_eq!(got[0].reference, b"ACGT");
    }

    /// Evidence for one event accumulates: the best column in a run speaks for
    /// it, so a long deletion is not dismissed for one poor base.
    #[test]
    fn a_run_takes_the_confidence_of_its_best_column() {
        let mut lo = d(Op::Deletion, 10, b'A', b'-');
        lo.confidence = Confidence::Low;
        let mut hi = d(Op::Deletion, 11, b'C', b'-');
        hi.confidence = Confidence::High;
        let mut lo2 = d(Op::Deletion, 12, b'G', b'-');
        lo2.confidence = Confidence::Low;

        let got = merge(&[lo.clone(), hi, lo2.clone()], 1000);
        assert_eq!(got.len(), 1);
        assert_eq!(got[0].confidence, Confidence::High);

        // ... and `Unknown` outranks `Low`, matching `Report::clean`.
        let mut unk = d(Op::Deletion, 11, b'C', b'-');
        unk.confidence = Confidence::Unknown;
        let got = merge(&[lo, unk, lo2], 1000);
        assert_eq!(got[0].confidence, Confidence::Unknown);
    }

    // --- consequence --------------------------------------------------

    /// 47 bases: ten of flank, a nine-codon CDS at 11..37, ten of flank.
    ///
    /// Codons, 1-based on the reference:
    /// 11-13 ATG M · 14-16 AAA K · 17-19 GGG G · 20-22 TTT F · 23-25 CCC P
    /// 26-28 GAA E · 29-31 TGC C · 32-34 GAT D · 35-37 TAA *
    const FLANK5: &[u8] = b"GGGGGGGGGG";
    const CODING: &[u8] = b"ATGAAAGGGTTTCCCGAATGCGATTAA";
    const FLANK3: &[u8] = b"CCCCCCCCCC";

    fn plasmid() -> Vec<u8> {
        [FLANK5, CODING, FLANK3].concat()
    }

    fn fwd() -> Cds {
        Cds::new("test", vec![(11, 37)], false)
    }

    fn code() -> Code {
        pl_core::translate::table(1).expect("the standard code exists")
    }

    fn sub(at: u64, from: u8, to: u8) -> Change {
        Change {
            kind: Op::Mismatch,
            at,
            reference: vec![from],
            query: vec![to],
            confidence: Confidence::Unknown,
        }
    }

    fn del(at: u64, bases: &[u8]) -> Change {
        Change {
            kind: Op::Deletion,
            at,
            reference: bases.to_vec(),
            query: Vec::new(),
            confidence: Confidence::Unknown,
        }
    }

    fn ins(at: u64, bases: &[u8]) -> Change {
        Change {
            kind: Op::Insertion,
            at,
            reference: Vec::new(),
            query: bases.to_vec(),
            confidence: Confidence::Unknown,
        }
    }

    fn of(changes: &[Change]) -> Result<Consequence, NoConsequence> {
        let p = plasmid();
        let n = p.len() as u64;
        consequence(&fwd(), &p, changes, n, &code())
    }

    #[test]
    fn the_reference_protein_is_what_the_cds_encodes() {
        // Proves the fixture before anything is asked of it: every test below
        // compares against this, so a wrong extraction would make them all
        // agree about the wrong thing.
        let c = of(&[sub(14, b'A', b'G')]).unwrap();
        assert_eq!(
            c.before,
            b"MKGFPECD*",
            "{}",
            String::from_utf8_lossy(&c.before)
        );
    }

    #[test]
    fn a_third_position_change_can_be_silent() {
        let c = of(&[sub(16, b'A', b'G')]).unwrap(); // AAA -> AAG, both Lys
        assert_eq!(c.effect, Effect::Synonymous);
        assert_eq!(c.after, b"MKGFPECD*");
        assert_eq!(c.first_changed, None);
        assert_eq!(c.bases, 0);
        assert!(!c.effect.is_damaging());
    }

    #[test]
    fn a_first_position_change_substitutes_a_residue() {
        let c = of(&[sub(14, b'A', b'G')]).unwrap(); // AAA -> GAA, Lys -> Glu
        assert_eq!(c.effect, Effect::Missense);
        assert_eq!(c.after, b"MEGFPECD*");
        assert_eq!(c.first_changed, Some(2));
        assert_eq!(c.bases, 0);
    }

    #[test]
    fn a_change_that_creates_a_stop_is_a_premature_stop() {
        let c = of(&[sub(31, b'C', b'A')]).unwrap(); // TGC -> TGA
        assert_eq!(c.effect, Effect::Nonsense);
        assert_eq!(c.after, b"MKGFPE*D*");
        assert_eq!(c.first_changed, Some(7));
    }

    #[test]
    fn losing_one_base_shifts_the_frame() {
        let c = of(&[del(20, b"T")]).unwrap();
        assert_eq!(c.effect, Effect::Frameshift);
        assert_eq!(c.bases, -1);
        // Residue 6, not residue 4, although base 20 is in codon 4: the frame
        // slides `TTT` to `TTC`, which is still Phe, and `CCC` to `CCG`, which
        // is still Pro. The first residue a reader would *see* change is two
        // codons past the deletion. Worth pinning, because reporting the
        // deleted base's codon as "the first affected residue" is a plausible
        // and wrong thing for this field to mean.
        assert_eq!(c.first_changed, Some(6));
        assert_eq!(
            c.after,
            b"MKGFPNAI",
            "{}",
            String::from_utf8_lossy(&c.after)
        );
    }

    #[test]
    fn losing_a_whole_codon_keeps_the_frame() {
        let c = of(&[del(20, b"TTT")]).unwrap();
        assert_eq!(c.effect, Effect::InFrame);
        assert_eq!(c.bases, -3);
        assert_eq!(
            c.after,
            b"MKGPECD*",
            "{}",
            String::from_utf8_lossy(&c.after)
        );
    }

    #[test]
    fn breaking_the_initiator_outranks_everything_else() {
        // ATG -> ACG, which table 1 does not read as a start.
        let c = of(&[sub(12, b'T', b'C')]).unwrap();
        assert_eq!(c.effect, Effect::StartLost);
        // The substitution is also a missense; the severe label is the one
        // reported, and the proteins are there to show both.
        assert_eq!(c.before, b"MKGFPECD*");
        assert_eq!(c.after, b"TKGFPECD*");
    }

    #[test]
    fn breaking_the_terminal_stop_is_stop_lost() {
        let c = of(&[sub(35, b'T', b'C')]).unwrap(); // TAA -> CAA
        assert_eq!(c.effect, Effect::StopLost);
        assert_eq!(c.after, b"MKGFPECDQ");
        assert!(
            !c.after.contains(&b'*'),
            "and the reading is not continued past the annotation"
        );
    }

    #[test]
    fn a_change_outside_the_region_is_untouched() {
        assert_eq!(of(&[sub(5, b'G', b'A')]), Err(NoConsequence::Untouched));
        assert_eq!(of(&[sub(45, b'C', b'A')]), Err(NoConsequence::Untouched));
    }

    /// Bases inserted immediately before the start codon change the ribosome
    /// binding site, not the protein. Counting them as coding would report a
    /// frameshift in an intact gene.
    #[test]
    fn an_insertion_at_the_boundary_is_not_a_frameshift() {
        assert_eq!(
            of(&[ins(11, b"GG")]),
            Err(NoConsequence::Untouched),
            "two bases before the ATG must not shift this gene's frame"
        );
        // One base further in, it is coding and it does shift.
        let c = of(&[ins(12, b"GG")]).unwrap();
        assert_eq!(c.effect, Effect::StartLost, "AGGTG is no initiator");
        assert_eq!(c.bases, 2);
    }

    #[test]
    fn an_insertion_inside_the_region_is_applied() {
        let c = of(&[ins(14, b"GGG")]).unwrap();
        assert_eq!(c.effect, Effect::InFrame);
        assert_eq!(c.bases, 3);
        assert_eq!(
            c.after,
            b"MGKGFPECD*",
            "{}",
            String::from_utf8_lossy(&c.after)
        );
    }

    #[test]
    fn the_sentence_names_residues_only_when_the_frame_holds() {
        let swap = of(&[sub(14, b'A', b'G')]).unwrap();
        assert_eq!(swap.describe(), "missense at residue 2 of 9: K → E");

        let silent = of(&[sub(16, b'A', b'G')]).unwrap();
        assert_eq!(silent.describe(), "synonymous");

        // After an indel every residue downstream differs, so naming one pair
        // would read as the whole finding.
        let shifted = of(&[del(20, b"T")]).unwrap();
        assert_eq!(shifted.describe(), "frameshift at residue 6 of 9 (-1 bp)");
        assert!(
            !shifted.describe().contains('→'),
            "a frameshift must not be reported as one residue swap: {}",
            shifted.describe()
        );

        let codon = of(&[del(20, b"TTT")]).unwrap();
        assert_eq!(codon.describe(), "in-frame indel at residue 4 of 9 (-3 bp)");
    }

    // --- codon_positions: residue -> the bases that spell it ----------

    #[test]
    fn the_positions_of_a_codon_are_the_bases_the_translation_read() {
        // The test that makes the other four worth keeping. Reading the
        // reference at the reported positions — complementing on the minus
        // strand, which is what `reverse` means — must reproduce
        // `coding_sequence` exactly. Any disagreement between the order
        // positions are reported in and the order bases are read in shows up
        // here, on both strands, without this test having to know what that
        // order is.
        for (cds, plasmid) in [(fwd(), plasmid()), (rev(), reverse_plasmid())] {
            let reading = coding_sequence(&cds, &plasmid).unwrap();
            let spelled: Vec<u8> = codon_positions(&cds, &plasmid)
                .unwrap()
                .iter()
                .flatten()
                .map(|&p| {
                    let b = plasmid[(p - 1) as usize];
                    if cds.reverse {
                        pl_core::reverse_complement(&[b])[0]
                    } else {
                        b
                    }
                })
                .collect();
            // `reading` keeps a trailing partial codon and `spelled` cannot,
            // so compare over the codons both describe.
            assert_eq!(
                spelled,
                reading[..spelled.len()],
                "{} spelled {} but reads {}",
                cds.name,
                String::from_utf8_lossy(&spelled),
                String::from_utf8_lossy(&reading),
            );
            assert_eq!(reading.len() - spelled.len(), reading.len() % 3);
        }
    }

    #[test]
    fn a_forward_gene_counts_its_codons_up_the_plus_strand() {
        let p = codon_positions(&fwd(), &plasmid()).unwrap();
        assert_eq!(p.len(), 9, "nine codons in a 27 bp CDS");
        assert_eq!(p[0], [11, 12, 13], "ATG");
        assert_eq!(p[8], [35, 36, 37], "the stop");
    }

    #[test]
    fn a_reverse_gene_counts_its_codons_down_the_plus_strand() {
        // The case a second copy of the ordering rule gets wrong: residue 1 of
        // a minus-strand gene is at the region's HIGHEST plus-strand
        // coordinates, and its three bases descend.
        let p = codon_positions(&rev(), &reverse_plasmid()).unwrap();
        assert_eq!(p.len(), 9);
        assert_eq!(p[0], [37, 36, 35], "the start codon is at the far end");
        assert_eq!(p[8], [13, 12, 11], "the stop codon is at the near end");
    }

    #[test]
    fn codon_start_moves_the_first_codon_and_drops_a_codon() {
        // `/codon_start=2` skips one base from the gene's own 5' end, so the
        // first codon starts one later and the 27 bases now hold eight whole
        // codons and two over.
        let mut c = fwd();
        c.codon_start = 2;
        let p = codon_positions(&c, &plasmid()).unwrap();
        assert_eq!(p.len(), 8);
        assert_eq!(p[0], [12, 13, 14]);

        let mut r = rev();
        r.codon_start = 2;
        let q = codon_positions(&r, &reverse_plasmid()).unwrap();
        assert_eq!(q.len(), 8);
        assert_eq!(q[0], [36, 35, 34], "one in from the far end, not the near");
    }

    #[test]
    fn a_gene_spliced_across_the_origin_numbers_its_codons_through_the_join() {
        // Two spans, the second starting at base 1 — which is how an
        // origin-crossing CDS arrives from `cds_of`. The codon straddling the
        // join must name bases from both spans.
        let c = Cds::new("wrap", vec![(46, 47), (1, 4)], false);
        let p = codon_positions(&c, &plasmid()).unwrap();
        assert_eq!(p.len(), 2);
        assert_eq!(p[0], [46, 47, 1], "the join is inside this codon");
        assert_eq!(p[1], [2, 3, 4]);
    }

    #[test]
    fn a_region_too_short_for_one_codon_is_refused_rather_than_rounded() {
        let c = Cds::new("stub", vec![(11, 12)], false);
        assert_eq!(
            codon_positions(&c, &plasmid()),
            Err(NoConsequence::TooShort)
        );
    }

    // --- the reverse strand, which is where this kind of code breaks ----

    fn reverse_plasmid() -> Vec<u8> {
        [FLANK5, &pl_core::reverse_complement(CODING)[..], FLANK3].concat()
    }

    fn rev() -> Cds {
        Cds::new("test-rev", vec![(11, 37)], true)
    }

    fn of_rev(changes: &[Change]) -> Result<Consequence, NoConsequence> {
        let p = reverse_plasmid();
        let n = p.len() as u64;
        consequence(&rev(), &p, changes, n, &code())
    }

    #[test]
    fn a_reverse_strand_gene_encodes_the_same_protein() {
        // The same nine codons, written on the other strand. If extraction or
        // complementing were wrong, every reverse test below would be
        // comparing two wrong proteins and could still agree.
        let c = of_rev(&[sub(34, b'T', b'C')]).unwrap();
        assert_eq!(
            c.before,
            b"MKGFPECD*",
            "{}",
            String::from_utf8_lossy(&c.before)
        );
    }

    /// The test that catches a missing complement. Gene base 4 is Lys's first
    /// A; on the plus strand that is position 34 and it reads `T`. Changing it
    /// to `C` makes the gene read `G`, so Lys becomes Glu — the same answer
    /// the forward fixture gives for its own position 14.
    #[test]
    fn a_plus_strand_change_is_complemented_for_a_minus_strand_gene() {
        let c = of_rev(&[sub(34, b'T', b'C')]).unwrap();
        assert_eq!(c.effect, Effect::Missense);
        assert_eq!(
            c.after,
            b"MEGFPECD*",
            "{}",
            String::from_utf8_lossy(&c.after)
        );
        assert_eq!(c.first_changed, Some(2));
    }

    #[test]
    fn a_minus_strand_initiator_is_at_the_high_coordinate_end() {
        // The gene's ATG occupies plus-strand 35..37 (as CAT). Breaking the
        // middle base there is start-lost; breaking 11..13 is at the far end
        // of the protein, not its start.
        let c = of_rev(&[sub(36, b'A', b'G')]).unwrap();
        assert_eq!(c.effect, Effect::StartLost, "{c:#?}");

        let c = of_rev(&[sub(11, b'T', b'C')]).unwrap();
        assert_ne!(
            c.effect,
            Effect::StartLost,
            "the low-coordinate end of a minus-strand gene is its 3' end"
        );
    }

    #[test]
    fn a_minus_strand_insertion_at_the_initiator_boundary_is_untouched() {
        // The gene's 5' end is the HIGH coordinate, so the boundary that must
        // be excluded is the other one from the forward case. Inserting before
        // plus-strand 38 is outside the span entirely; the case that matters
        // is an insertion recorded at the span's own 3'-most plus position.
        assert_eq!(
            of_rev(&[ins(38, b"GG")]),
            Err(NoConsequence::Untouched),
            "beyond the span"
        );
        assert_eq!(
            of_rev(&[ins(11, b"GG")]),
            Err(NoConsequence::Untouched),
            "before plus-strand 11 is 3' of this gene's stop"
        );
    }

    /// GenBank writes its sequence in lower case, which is the shape this
    /// arrives in from disk — so the whole module is normally run on bases no
    /// test above uses.
    #[test]
    fn a_lower_case_molecule_reads_the_same_as_an_upper_case_one() {
        let upper = plasmid();
        let lower = upper.to_ascii_lowercase();
        let changes = [sub(14, b'a', b'g')];
        let hi = consequence(
            &fwd(),
            &upper,
            &[sub(14, b'A', b'G')],
            upper.len() as u64,
            &code(),
        )
        .unwrap();
        let lo = consequence(&fwd(), &lower, &changes, lower.len() as u64, &code()).unwrap();
        assert_eq!(
            lo.before,
            hi.before,
            "{}",
            String::from_utf8_lossy(&lo.before)
        );
        assert_eq!(lo.effect, Effect::Missense);
        assert_eq!(lo.first_changed, Some(2));
    }

    // --- /codon_start ---------------------------------------------------

    #[test]
    fn codon_start_two_drops_the_region_s_first_base() {
        let p = plasmid();
        let mut c = Cds::new("offset", vec![(10, 37)], false);
        c.codon_start = 2;
        // One base of flank is inside the span; `/codon_start=2` says the
        // first codon begins after it, so this must read as the same protein
        // the in-frame annotation gives.
        let got = consequence(&c, &p, &[sub(14, b'A', b'G')], p.len() as u64, &code()).unwrap();
        assert_eq!(
            got.before,
            b"MKGFPECD*",
            "{}",
            String::from_utf8_lossy(&got.before)
        );
        assert_eq!(got.effect, Effect::Missense);

        // Without honouring it, the same span is a different protein -- which
        // is what makes this a correctness field and not a formatting one.
        let flat = Cds::new("flat", vec![(10, 37)], false);
        let other =
            consequence(&flat, &p, &[sub(14, b'A', b'G')], p.len() as u64, &code()).unwrap();
        assert_ne!(other.before, got.before);
    }

    /// `/codon_start` counts from the gene's 5' end, which on a minus-strand
    /// gene is the highest plus-strand coordinate. Trimming before flipping
    /// drops the base beside the stop codon instead and leaves the frame as
    /// wrong as doing nothing.
    #[test]
    fn codon_start_on_a_minus_strand_gene_trims_the_high_coordinate_end() {
        let p = reverse_plasmid();
        let mut c = Cds::new("offset-rev", vec![(11, 38)], true);
        c.codon_start = 2;
        let got = consequence(&c, &p, &[sub(34, b'T', b'C')], p.len() as u64, &code()).unwrap();
        assert_eq!(
            got.before,
            b"MKGFPECD*",
            "{}",
            String::from_utf8_lossy(&got.before)
        );
        assert_eq!(got.after, b"MEGFPECD*");
    }

    #[test]
    fn a_codon_start_outside_one_to_three_is_read_as_one() {
        let p = plasmid();
        let in_frame = consequence(&fwd(), &p, &[sub(14, b'A', b'G')], p.len() as u64, &code());
        for bad in [0u8, 4, 255] {
            let mut c = Cds::new("x", vec![(11, 37)], false);
            c.codon_start = bad;
            assert_eq!(
                consequence(&c, &p, &[sub(14, b'A', b'G')], p.len() as u64, &code())
                    .map(|v| v.before),
                in_frame.clone().map(|v| v.before),
                "/codon_start={bad} must not shift the frame"
            );
        }
    }

    // --- reading a region off a feature ---------------------------------

    fn feature(kind: &str, name: &str, segs: &[(u64, u64)], reverse: bool) -> pl_core::Feature {
        let mut f = pl_core::Feature::new(name, kind);
        f.strand = if reverse {
            pl_core::Strand::Reverse
        } else {
            pl_core::Strand::Forward
        };
        f.segments = segs
            .iter()
            .map(|&(s, e)| pl_core::Segment::new(s, e))
            .collect();
        f
    }

    #[test]
    fn only_a_cds_is_read_as_a_coding_region() {
        assert!(cds_of(&feature("CDS", "g", &[(11, 37)], false), 47).is_some());
        // Case, because GenBank keys are written as they are written.
        assert!(cds_of(&feature("cds", "g", &[(11, 37)], false), 47).is_some());
        for kind in ["misc_feature", "promoter", "gene", "rep_origin"] {
            assert!(
                cds_of(&feature(kind, "g", &[(11, 37)], false), 47).is_none(),
                "{kind} is not translated, so it has no protein to break"
            );
        }
    }

    /// The shape SnapGene stores and `Molecule::rotate` manufactures: one
    /// inverted segment meaning "across the origin". Read as given it names
    /// bases 2677 to 7 and is simply out of range.
    #[test]
    fn an_inverted_segment_becomes_the_two_part_join_it_means() {
        let got = cds_of(&feature("CDS", "wrap", &[(40, 9)], false), 47).unwrap();
        assert_eq!(got.spans, vec![(40, 47), (1, 9)]);
    }

    #[test]
    fn a_segment_past_the_end_is_refused_rather_than_clamped() {
        assert!(cds_of(&feature("CDS", "g", &[(11, 99)], false), 47).is_none());
        assert!(cds_of(&feature("CDS", "g", &[(0, 20)], false), 47).is_none());
        assert!(cds_of(&feature("CDS", "g", &[], false), 47).is_none());
    }

    #[test]
    fn an_unnamed_region_is_called_by_its_key() {
        let got = cds_of(&feature("CDS", "", &[(11, 37)], false), 47).unwrap();
        assert_eq!(got.name, "CDS", "an empty label must not print as nothing");
    }

    #[test]
    fn codon_start_and_transl_table_are_read_off_the_qualifiers() {
        let mut f = feature("CDS", "g", &[(11, 37)], false);
        f.qualifiers.push(("codon_start".into(), Some("2".into())));
        f.qualifiers.push(("transl_table".into(), Some("2".into())));
        assert_eq!(cds_of(&f, 47).unwrap().codon_start, 2);
        assert_eq!(code_of(&f, code()).id, 2, "the feature's own table wins");

        // A missing or unreadable qualifier falls back, it does not guess.
        let plain = feature("CDS", "g", &[(11, 37)], false);
        assert_eq!(cds_of(&plain, 47).unwrap().codon_start, 1);
        assert_eq!(code_of(&plain, code()).id, 1);
        let mut junk = feature("CDS", "g", &[(11, 37)], false);
        junk.qualifiers
            .push(("transl_table".into(), Some("99".into())));
        junk.qualifiers
            .push(("codon_start".into(), Some("x".into())));
        assert_eq!(code_of(&junk, code()).id, 1, "table 99 does not exist");
        assert_eq!(cds_of(&junk, 47).unwrap().codon_start, 1);
    }

    #[test]
    fn effects_lists_only_the_regions_a_change_reaches() {
        let mol = pl_core::Molecule {
            seq: plasmid(),
            features: vec![
                feature("CDS", "gene", &[(11, 37)], false),
                feature("misc_feature", "tag", &[(1, 10)], false),
            ],
            ..Default::default()
        };
        let inside = effects(&mol, &[sub(14, b'A', b'G')], code());
        assert_eq!(inside.len(), 1);
        assert_eq!(inside[0].cds, "gene");
        assert_eq!(inside[0].effect, Effect::Missense);

        assert!(
            effects(&mol, &[sub(5, b'G', b'A')], code()).is_empty(),
            "a change in the flank alters no protein, and an empty answer must \
             mean that rather than mean nothing was examined"
        );
        assert!(effects(&mol, &[], code()).is_empty());
    }

    // --- shapes that must not panic ------------------------------------

    #[test]
    fn an_annotation_off_the_end_is_refused_not_clamped() {
        let p = plasmid();
        let n = p.len() as u64;
        let c = Cds::new("x", vec![(11, 9999)], false);
        assert_eq!(
            consequence(&c, &p, &[sub(14, b'A', b'G')], n, &code()),
            Err(NoConsequence::OutOfRange)
        );
    }

    #[test]
    fn a_region_too_short_for_a_codon_has_no_reading() {
        let p = plasmid();
        let n = p.len() as u64;
        for spans in [vec![(11u64, 12u64)], vec![(11, 11)], vec![]] {
            let c = Cds::new("x", spans, false);
            assert_eq!(
                consequence(&c, &p, &[sub(11, b'A', b'G')], n, &code()),
                Err(NoConsequence::TooShort)
            );
        }
    }

    #[test]
    fn an_inverted_or_zero_span_is_refused() {
        let p = plasmid();
        let n = p.len() as u64;
        for spans in [vec![(37u64, 11u64)], vec![(0, 10)]] {
            let c = Cds::new("x", spans, false);
            assert_eq!(
                consequence(&c, &p, &[sub(14, b'A', b'G')], n, &code()),
                Err(NoConsequence::OutOfRange)
            );
        }
    }

    /// A gene written as a GenBank join across the origin: the splice is in
    /// the span list, and a change on either side of it is in the same gene.
    #[test]
    fn a_gene_across_the_origin_reads_as_one_transcript() {
        // 30 bases; the gene is the last 12 plus the first 15 = 27.
        let mut p = vec![b'G'; 30];
        p[18..30].copy_from_slice(&CODING[..12]);
        p[0..15].copy_from_slice(&CODING[12..]);
        let n = p.len() as u64;
        let c = Cds::new("wrap", vec![(19, 30), (1, 15)], false);
        let got = consequence(&c, &p, &[sub(22, b'A', b'G')], n, &code()).unwrap();
        assert_eq!(
            got.before,
            b"MKGFPECD*",
            "{}",
            String::from_utf8_lossy(&got.before)
        );
        // Plus-strand 22 is the gene's base 4, the first A of Lys.
        assert_eq!(got.effect, Effect::Missense);
        assert_eq!(got.after, b"MEGFPECD*");

        // And a change in the part after the origin is in the same gene.
        // Plus-strand 9 is the gene's base 21, the last base of `TGC`.
        let got = consequence(&c, &p, &[sub(9, b'C', b'A')], n, &code()).unwrap();
        assert_eq!(got.effect, Effect::Nonsense, "{got:#?}");
        assert_eq!(got.first_changed, Some(7));
    }

    #[test]
    fn two_changes_together_can_cancel_what_each_does_alone() {
        // The claim in `consequence`'s docs, asserted rather than asserted of.
        let one = of(&[del(20, b"T")]).unwrap();
        assert_eq!(one.effect, Effect::Frameshift);
        let other = of(&[ins(26, b"A")]).unwrap();
        assert_eq!(other.effect, Effect::Frameshift);

        let both = of(&[del(20, b"T"), ins(26, b"A")]).unwrap();
        assert_eq!(both.bases, 0, "the lengths cancel");
        assert_ne!(
            both.effect,
            Effect::Frameshift,
            "two compensating indels are not a frameshift: {both:#?}"
        );
    }

    #[test]
    fn a_run_straddling_the_boundary_is_applied_only_inside_it() {
        // Four bases substituted from 9 to 12: 9 and 10 are flank, 11 and 12
        // are the start codon's first two bases.
        let c = Change {
            kind: Op::Mismatch,
            at: 9,
            reference: b"GGAT".to_vec(),
            query: b"AACC".to_vec(),
            confidence: Confidence::Unknown,
        };
        let got = of(&[c]).unwrap();
        assert_eq!(got.bases, 0, "no length change from a substitution");
        assert_eq!(
            got.effect,
            Effect::StartLost,
            "CCG is no initiator: {got:#?}"
        );
    }
}
