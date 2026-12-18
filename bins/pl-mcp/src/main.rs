//! An MCP server over stdio, so an assistant can ask about a plasmid.
//!
//! # What it will and will not do
//!
//! Every tool here is **read-only**. It reads files the caller names and
//! computes answers; nothing writes, converts, or edits. An assistant driving a
//! tool server is exactly the situation where an accidental overwrite is
//! unrecoverable, and there is no undo across a process boundary. Conversion
//! and editing stay in `pl`, where a person typed the command.
//!
//! # It says what it does not know
//!
//! The results carry the same caveats the CLI prints. Feature annotation
//! reports how many of the records it searched a named curator has signed off,
//! and searches only those unless `include_proposed` asks for the rest, rather
//! than returning names as facts; the gel says it is a model and not a
//! measurement. An assistant will repeat whatever it is handed, so anything
//! hedged in the terminal has to be hedged here too, or the hedge is lost
//! exactly where it matters most.
//!
//! That first sentence gave the reviewed count as "currently none" from
//! 2026-07-28 until 2026-08-09. It was written on the morning the sign-off
//! table was still empty and was false by that evening, when the rows were
//! signed — the same sentence this project has since corrected in `README.md`,
//! `features/SIGNOFF.tsv`, `Db::builtin`'s rustdoc and the `annotate` tool
//! schema below. No count is written here in its place, for the reason
//! `Db::builtin`'s rustdoc gives: ask `pl_features::Db::review_counts`, and do
//! not believe a count written into a doc comment. A `//!` block crosses no
//! wire, so what this misled was not an assistant but whoever opened the file
//! to check the project's central trust claim, and
//! `the_module_header_describes_the_database_that_ships` now reads it.
//!
//! The rule two paragraphs up — anything hedged in the terminal has to be
//! hedged here too — is not self-executing, and it has now been broken four
//! times. Three on 2026-07-28 (`AUDIT-2026-07-28` #67, #68 and #89: a truncated
//! fragment list with no truncation marker, a genetic code silently
//! substituted, an empty ORF result with no threshold to read it against) and
//! once on 2026-08-13, when `annotate` was found to be dropping two of the
//! three qualifiers `pl annotate` appends to a hit — including `crosses
//! origin`, without which the reversed coordinate pair of an origin-spanning
//! feature is not merely unhedged but unreadable. `annotate` now also heads its
//! reply with the molecule's length and topology, as the CLI does, because a
//! wrapped range means nothing without them. One qualifier is still terminal
//! only and is named where it is skipped rather than left to be rediscovered:
//! `Annotation::fusion_orf`. The moral each time is the same and it is a
//! process one — a new field on a result type is a new hedge to route, and this
//! file is downstream of every one of them.
//!
//! # No dependencies
//!
//! JSON-RPC 2.0 over stdio, with [`json`] doing the parsing. The correctness
//! crates take no dependencies and this is their front door.

mod json;

use std::io::{BufRead, Read, Write};

use json::{arr, obj, s, Value};

const PROTOCOL: &str = "2024-11-05";

/// The most a single JSON-RPC request line may be before it is refused. A
/// well-formed request is tiny; an unterminated or oversized line must not be
/// allowed to buffer without bound (and then 4x-amplify into a `Vec<char>` in
/// the parser).
const MAX_REQUEST: usize = 16 * 1024 * 1024;

fn main() {
    let stdin = std::io::stdin();
    let mut reader = stdin.lock();
    let mut out = std::io::stdout();
    while let Ok(Some((bytes, overflowed))) = read_request(&mut reader, MAX_REQUEST) {
        if overflowed {
            let r = error_for(&Value::Null, -32700, "request line exceeds the size limit");
            let _ = writeln!(out, "{}", json::write(&r));
            let _ = out.flush();
            continue;
        }
        let Ok(line) = String::from_utf8(bytes) else {
            let r = error_for(&Value::Null, -32700, "request line is not valid UTF-8");
            let _ = writeln!(out, "{}", json::write(&r));
            let _ = out.flush();
            continue;
        };
        if line.trim().is_empty() {
            continue;
        }
        let response = match json::parse(&line) {
            // A panic in a parser below (the format readers are thousands of LOC
            // over hostile input) must degrade this one request, not kill the
            // long-lived server for every request after it. A notification still
            // gets no reply, even on panic.
            Ok(req) => {
                match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| handle(&req))) {
                    Ok(r) => r,
                    Err(_) => req.get("id").map(|id| {
                        error_for(id, -32603, "internal error while handling the request")
                    }),
                }
            }
            Err(e) => Some(error_for(
                &Value::Null,
                -32700,
                &format!("parse error: {e}"),
            )),
        };
        // A notification has no id and gets no reply — answering one is a
        // protocol violation that some clients treat as fatal.
        if let Some(r) = response {
            let _ = writeln!(out, "{}", json::write(&r));
            let _ = out.flush();
        }
    }
}

/// Read one `\n`-terminated request line without ever buffering more than `cap`
/// bytes. Returns `Ok(None)` at EOF, or `Ok(Some((bytes, overflowed)))` where
/// `overflowed` marks a line that exceeded `cap` — its content is dropped and
/// the caller refuses it, so one long line cannot exhaust memory.
fn read_request(r: &mut impl BufRead, cap: usize) -> std::io::Result<Option<(Vec<u8>, bool)>> {
    let mut line = Vec::new();
    let mut overflowed = false;
    loop {
        let available = r.fill_buf()?;
        if available.is_empty() {
            return Ok(if line.is_empty() && !overflowed {
                None
            } else {
                Some((line, overflowed))
            });
        }
        match available.iter().position(|&b| b == b'\n') {
            Some(i) => {
                if !overflowed && line.len() + i <= cap {
                    line.extend_from_slice(&available[..i]);
                } else {
                    overflowed = true;
                    line.clear();
                }
                r.consume(i + 1);
                return Ok(Some((line, overflowed)));
            }
            None => {
                let n = available.len();
                if !overflowed && line.len() + n <= cap {
                    line.extend_from_slice(available);
                } else {
                    overflowed = true;
                    line.clear();
                }
                r.consume(n);
            }
        }
    }
}

fn handle(req: &Value) -> Option<Value> {
    let id = req.get("id").cloned().unwrap_or(Value::Null);
    let method = req.get("method").and_then(Value::as_str).unwrap_or("");
    let is_notification = req.get("id").is_none();

    let result = match method {
        "initialize" => Ok(obj(vec![
            ("protocolVersion", s(PROTOCOL)),
            ("capabilities", obj(vec![("tools", obj(vec![]))])),
            (
                "serverInfo",
                obj(vec![
                    ("name", s("polylinker")),
                    ("version", s(env!("CARGO_PKG_VERSION"))),
                ]),
            ),
        ])),
        "notifications/initialized" | "initialized" => return None,
        "tools/list" => Ok(obj(vec![("tools", arr(tool_list()))])),
        "tools/call" => call(req.get("params").unwrap_or(&Value::Null)),
        other => Err(format!("unknown method {other:?}")),
    };

    if is_notification {
        return None;
    }
    Some(match result {
        Ok(v) => obj(vec![("jsonrpc", s("2.0")), ("id", id), ("result", v)]),
        Err(e) => error_for(&id, -32601, &e),
    })
}

fn error_for(id: &Value, code: i64, message: &str) -> Value {
    obj(vec![
        ("jsonrpc", s("2.0")),
        ("id", id.clone()),
        (
            "error",
            obj(vec![
                ("code", Value::Number(code as f64)),
                ("message", s(message)),
            ]),
        ),
    ])
}

/// A tool's JSON Schema, in the shape MCP expects.
fn tool(name: &str, description: &str, props: Vec<(&str, &str, &str)>, required: &[&str]) -> Value {
    let mut p = std::collections::BTreeMap::new();
    for (k, ty, desc) in props {
        p.insert(
            k.to_string(),
            obj(vec![("type", s(ty)), ("description", s(desc))]),
        );
    }
    obj(vec![
        ("name", s(name)),
        ("description", s(description)),
        (
            "inputSchema",
            obj(vec![
                ("type", s("object")),
                ("properties", Value::Object(p)),
                ("required", arr(required.iter().map(|r| s(*r)).collect())),
            ]),
        ),
    ])
}

fn tool_list() -> Vec<Value> {
    // The topic enumeration is generated from `pl_doc::TOPICS` rather than
    // written out, because a second hand-written list goes out of date against
    // the first the next time a topic is added — and here it already had. The
    // string shipped nine of eleven names, missing `cloning` and `design`, on
    // the one surface where the enumeration IS the machine-readable contract:
    // an assistant that wants the methods paragraph for a primer *design*
    // finds no `design`, calls `methods(topic="primers")`, and gets a
    // well-formed methods paragraph about primer *binding sites* instead. The
    // GUI builds its list this way already; this is the same decision.
    let topics = pl_doc::TOPICS
        .iter()
        .map(|t| t.name)
        .collect::<Vec<_>>()
        .join(", ");
    // And the ladders, for the same reason the topics are generated: a
    // hand-written list of names that already exist in code is a list that
    // will be wrong the first time one is added. `pl gel` builds its error
    // message from `LADDERS` too, so the two surfaces cannot disagree about
    // which ladders ship.
    let ladders = pl_gel::LADDERS
        .iter()
        .map(|l| l.name)
        .collect::<Vec<_>>()
        .join(", ");
    // Third of the same kind. `State::ALL` is the one list; `pl find --state`
    // builds its error from it as well, so a caller who guesses a name wrong is
    // told the same set this schema offered.
    let states = pl_index::State::names();
    vec![
        tool(
            "read_molecule",
            "Summarise a plasmid file: length, topology, GC, features, format. \
             Reads .dna, GenBank and FASTA.",
            vec![("path", "string", "Path to the file")],
            &["path"],
        ),
        tool(
            "digest",
            "Where restriction enzymes cut, and the fragments they produce. \
             Both strands, across the origin of a circular molecule.",
            vec![
                ("path", "string", "Path to the file"),
                (
                    "enzymes",
                    "string",
                    "Comma-separated enzyme names; omit for all",
                ),
            ],
            &["path"],
        ),
        tool(
            "sequence_statistics",
            "What a sequence is made of and what its protein weighs: base \
             composition and GC, codon usage with RSCU, repeats that make a \
             construct hard to synthesise or keep, and -- for a chain of \
             residues -- mass, isoelectric point, extinction at 280 nm, GRAVY \
             and the instability index. Every figure is returned with what it \
             was computed from, so a GC fraction carries the bases it is over \
             and a mass carries how many residues it could not weigh. Note \
             that CAI is deliberately not offered: it is defined against a \
             reference set of highly expressed genes from one organism, and no \
             such set ships here.",
            vec![
                (
                    "path",
                    "string",
                    "Path to a sequence file; omit when giving `residues`",
                ),
                (
                    "residues",
                    "string",
                    "A protein sequence to report on instead of a file",
                ),
                (
                    "table",
                    "integer",
                    "NCBI genetic code for the codon families; default 1",
                ),
            ],
            &[],
        ),
        tool(
            "compare_molecules",
            "What changed between two sequence files: substitutions, insertions \
             and deletions as whole events rather than one row per base, and -- \
             where the reference annotates a CDS -- what each change does to the \
             protein, naming the gene. Rotation is handled: a circular molecule \
             has no first base, so two files of the same plasmid routinely start \
             at different points, and this reports that as the same sequence \
             written from a different origin instead of as every base changed. \
             Honours each feature's /codon_start and /transl_table. The strand a \
             gene sits on is accounted for, so a change is complemented before \
             it is read as a codon.",
            vec![
                ("reference", "string", "Path to the file to compare against"),
                ("query", "string", "Path to the file to compare"),
                (
                    "table",
                    "number",
                    "NCBI transl_table for features that name none; default 11",
                ),
                (
                    "circular",
                    "string",
                    "`true` or `false` to override the reference file's topology",
                ),
            ],
            &["reference", "query"],
        ),
        tool(
            "plan_mutation",
            "The inverse of compare_molecules: given a protein change you WANT, \
             which DNA change makes it. Names the codon now there, every codon \
             the genetic code allows for the residue asked for, how many bases \
             each costs, and how often the molecule's OWN annotated CDSs use \
             that codon -- there is no built-in host table, the preference is \
             measured from the construct in front of you and the number of \
             codons it was measured over is reported. Every candidate is \
             verified by applying it, re-extracting the coding sequence and \
             re-translating, so the effect reported is measured rather than \
             predicted; a candidate that does not produce the requested residue \
             is listed and labelled rather than dropped. Also reports a SILENT \
             COMPANION recoding nearby that creates or destroys a restriction \
             site unique in the whole plasmid, so clones can be screened by \
             digest instead of by sequencing -- the companion is checked to be \
             synonymous in EVERY gene covering those bases, not only in the one \
             being edited. Honours /codon_start, /transl_table and the strand. \
             Writes nothing.",
            vec![
                ("file", "string", "Path to the sequence file"),
                (
                    "residue",
                    "number",
                    "Which residue of the protein, counting from 1",
                ),
                (
                    "to",
                    "string",
                    "The residue wanted, as one letter (`*` for a stop). Omit \
                     for a silent recoding of the residue already there.",
                ),
                (
                    "cds",
                    "string",
                    "Which CDS, by its label. Required when the file annotates \
                     more than one.",
                ),
                (
                    "table",
                    "number",
                    "NCBI transl_table for features that name none; default 11",
                ),
                (
                    "window",
                    "number",
                    "How many residues either side to search for a silent \
                     companion; default 5. One oligo has to span both changes.",
                ),
            ],
            &["file", "residue"],
        ),
        tool(
            "melting_temperature",
            "Nearest-neighbour Tm for one or more oligos.",
            vec![("oligos", "string", "Comma-separated sequences")],
            &["oligos"],
        ),
        tool(
            "open_reading_frames",
            "ORFs in six frames, honouring the NCBI genetic code. Note that 13 of \
             the 27 codes do not treat TGA as a stop.",
            vec![
                ("path", "string", "Path to the file"),
                (
                    "table",
                    "number",
                    "NCBI transl_table number; default 11 (bacterial)",
                ),
                ("min_aa", "number", "Shortest ORF to report; default 30"),
            ],
            &["path"],
        ),
        tool(
            "checksum",
            // Split by topology rather than promising both invariances for
            // both, because only one of them is true of a linear molecule:
            // rotating a linear duplex makes a different molecule. The old
            // wording claimed rotation invariance for everything and the
            // linear branch did not even deliver strand invariance.
            "SEGUID v2 checksum. Circular: cdseguid, the same however the \
             molecule was rotated and whichever strand was written first. \
             Linear: ldseguid, the same whichever strand was written first. \
             The single-strand lsseguid is given too, labelled as covering \
             one strand and not the molecule.",
            vec![("path", "string", "Path to the file")],
            &["path"],
        ),
        tool(
            "annotate",
            // States the RULE, not a count. The previous wording said the
            // shipped database was "entirely unreviewed, so this returns
            // nothing unless include_proposed is set" — which was true of the
            // table this server was written against and false of the one it
            // ships with, where every row carries a curator. An assistant
            // reading it would have set include_proposed on every call to get
            // any answer at all, opting itself into exactly the unreviewed rows
            // the flag exists to keep out.
            "Find known features. Only rows a named curator has signed off are \
             searched unless include_proposed is set, and anything returned is a \
             suggestion to check against its cited accession rather than an \
             identification.",
            vec![
                ("path", "string", "Path to the file"),
                (
                    "include_proposed",
                    "boolean",
                    "Search records no human has signed off",
                ),
            ],
            &["path"],
        ),
        tool(
            "design_primers",
            "Pick a PCR primer pair for a region of a molecule, with the \
             thermodynamics, the attrition and the caveats attached. Reports \
             the footprint Tm of each primer, the amplicon length, an \
             annealing temperature per polymerase, and an off-target scan -- \
             which covers THIS TEMPLATE ONLY and is not a substitute for a \
             search against the host genome, as the report says on every run. \
             The Tm window is on this model's 50 mM Na+ scale, where an \
             ordinary PCR buffer sits about 5 C higher, so the numbers are \
             comparable to each other rather than to a bench thermocycler's. \
             A refusal carries the attrition tally -- how many candidates were \
             enumerated and what each criterion rejected -- rather than an \
             empty list, because `no pair` and `no pair under these \
             constraints` are different answers. Writes nothing: the oligos \
             are reported, not ordered.",
            vec![
                ("path", "string", "Path to the template file"),
                (
                    "region",
                    "string",
                    "The target as `A..B`, 1-based inclusive. On a circular \
                     molecule A > B means the region crosses the origin, which \
                     is ordinary on a plasmid.",
                ),
                (
                    "mode",
                    "string",
                    "`contain` (default): the product contains all of A..B and \
                     a primer may begin outside it -- cloning an ORF. \
                     `within`: both primers lie inside A..B -- a qPCR amplicon \
                     inside a gene.",
                ),
                (
                    "flank",
                    "integer",
                    "How far outside A..B a primer's outer end may sit, \
                     `contain` only; default 200. Zero pins the outer ends to A \
                     and B, which is what seamless cloning wants and is also \
                     the setting most likely to return nothing: measured on 35 \
                     plasmids, 12 designed and 23 refused.",
                ),
                (
                    "product",
                    "string",
                    "Amplicon length as `MIN..MAX`; default 100..3000. The \
                     AMPLICON's, so any 5' tails count toward it -- that is \
                     the molecule that runs on the gel.",
                ),
                (
                    "max_pairs",
                    "integer",
                    "How many pairs to report; default 5",
                ),
                (
                    "add_5",
                    "string",
                    "Add this enzyme's site as a 5' tail on the forward primer",
                ),
                ("add_3", "string", "... and on the reverse primer"),
                (
                    "skip_specificity",
                    "boolean",
                    "Skip the off-target scan. The report says so when set: \
                     this is the one thing the tool does that deferring \
                     specificity to BLAST does not.",
                ),
            ],
            &["path", "region"],
        ),
        tool(
            "verify_clone",
            "Did the clone work? Aligns Sanger reads to a reference and \
             reports, per read, which strand it is on, what span of the \
             reference it covers, its identity, every base that differs with \
             the basecaller's Phred score -- and, where the reference \
             annotates a CDS, what each difference does to the protein, naming \
             the gene. A read crossing the origin of a circular reference is \
             ordinary on a plasmid and is placed, not refused. Two asymmetries \
             are deliberate and are what make the verdict trustworthy: a read \
             that could not be placed is reported as placing nothing rather \
             than as a difference, since no bases were compared for it; and a \
             position carrying NO quality value counts against the read being \
             clean, because a file with no scores gives no grounds to dismiss a \
             difference. Reads .ab1 chromatograms, or bases given directly.",
            vec![
                (
                    "reference",
                    "string",
                    "Path to the reference file. Its CDS annotations are what \
                     turn `1432 C>T` into an answer about a protein, so a file \
                     carrying them says more than bare bases.",
                ),
                (
                    "reads",
                    "string",
                    "Comma-separated paths to .ab1 chromatograms",
                ),
                (
                    "read_sequence",
                    "string",
                    "Comma-separated bases to compare instead of a file. These \
                     carry no quality values, so every difference comes back \
                     undismissible.",
                ),
                (
                    "min_quality",
                    "integer",
                    "Phred at or above which to believe a difference; default 20",
                ),
                (
                    "table",
                    "integer",
                    "NCBI transl_table for features that name none; default 11",
                ),
                (
                    "all",
                    "boolean",
                    "List the differences below the quality threshold too. \
                     Both counts are reported either way, so the default hides \
                     nothing.",
                ),
            ],
            &["reference"],
        ),
        tool(
            "find_motif",
            "Where a sequence occurs, on both strands. Takes IUPAC degenerate \
             codes, so `GGTCTC` finds a BsaI site and `TATAWAW` a TATA box, \
             and reports each hit's strand, the bases actually found there, \
             and whether it wraps the origin. The topology comes from the \
             file: on a circular molecule a site spanning the origin is found \
             rather than missed, which is the whole difference between `no \
             hits` and the truth for a site in the last few bases of a \
             plasmid. This answers questions about a sequence you can write \
             down -- is this guide RNA target unique, does my insert already \
             carry the site I am about to cut with, where is the promoter -- \
             where `digest` knows only the enzymes it ships.",
            vec![
                ("path", "string", "Path to the file to search"),
                (
                    "motif",
                    "string",
                    "The sequence to find; IUPAC codes allowed (N, R, Y, W, S, ...)",
                ),
                (
                    "topology",
                    "string",
                    "`circular` or `linear`, to override what the file declares",
                ),
            ],
            &["path", "motif"],
        ),
        tool(
            "primer_sites",
            "Where a primer anneals to a template, and what part of it does \
             not. Every binding site comes back with its strand, its span, the \
             annealed footprint, any 5' tail hanging off the end, how many \
             mismatches the footprint carries, and a melting temperature OVER \
             THE FOOTPRINT ONLY -- a tail never contributes to Tm, and a \
             number that pretends otherwise is how a primer that works on \
             paper fails in the tube. A footprint carrying a mismatch gets no \
             Tm at all rather than an approximate one, because the \
             nearest-neighbour model behind it describes a perfect duplex and \
             would be wrong in the direction that kills the reaction. More \
             than one site is called out as such: a primer with two binding \
             sites is not specific to one place, whatever its Tm says. The \
             complement of `design_primers`, which picks a pair for a region; \
             this takes primers you already have and says what they will do.",
            vec![
                ("path", "string", "Path to the template file"),
                (
                    "primers",
                    "string",
                    "Comma-separated primer sequences, written 5' to 3'",
                ),
                (
                    "seed",
                    "integer",
                    "Length of the 3'-anchored exact seed; default 14",
                ),
                (
                    "exact",
                    "boolean",
                    "Stop the footprint at the first mismatch -- the \
                     pydna/SnapGene rule -- instead of extending through \
                     isolated ones. Leave it off for a mutagenesis primer, \
                     which carries the change it is introducing and still \
                     anneals.",
                ),
                (
                    "seed_mismatch",
                    "boolean",
                    "Allow one mismatch inside the seed, never at the 3' base",
                ),
            ],
            &["path", "primers"],
        ),
        tool(
            "simulate_gel",
            "Will this digest be readable on a gel? Runs the fragments against \
             a size ladder and reports where each band lands, in millimetres \
             -- and, the point of the tool, WHICH FRAGMENTS SHARE A BAND. Two \
             fragments a few hundred bp apart at 6 kb do not resolve on a 1% \
             gel, so a digest that looks diagnostic as a list of numbers can \
             be unreadable in the tube; those are reported as one band rather \
             than as two rows a reader would take for two. Fragments outside \
             the gel's resolving range are named as unplaceable instead of \
             being drawn at the edge. Every enzyme given goes in ONE tube, so \
             their cuts merge -- call again for a second lane. An intact \
             circle yields no fragments at all and says so, rather than one \
             band at the contour length. The mobility is modelled rather than \
             measured, and the answer carries that caveat so a number taken \
             from it is never mistaken for a measurement.",
            vec![
                ("path", "string", "Path to the file to digest"),
                (
                    "enzymes",
                    "string",
                    "Comma-separated enzyme names, all of them in one tube",
                ),
                (
                    "agarose",
                    "number",
                    "Percent agarose, 0.3 to 4; default 1.0",
                ),
                ("ladder", "string", ladders.as_str()),
                (
                    "band_mm",
                    "number",
                    "How wide a band is, in millimetres; default 1.5. This is \
                     the number that decides whether two fragments resolve.",
                ),
            ],
            &["path", "enzymes"],
        ),
        tool(
            "read_trace",
            "What a Sanger chromatogram says on its own: the basecaller's \
             sequence, how many of its calls are ambiguous, the mean Phred \
             quality and the sample name the run recorded. Where a human has \
             edited the trace that is reported, and THE MACHINE'S CALL IS WHAT \
             COMES BACK -- an .ab1 can hold both, and returning one while \
             saying nothing about the other is how a sequence nobody meant to \
             be read gets read. A file that never carried quality values is \
             distinguished from one whose values could not be read, because \
             those say different things about how far to trust the bases. To \
             check a read against a reference use `verify_clone`; this is the \
             read by itself.",
            vec![("path", "string", "Path to an .ab1 chromatogram")],
            &["path"],
        ),
        tool(
            "search_library",
            "Search a whole FOLDER of sequence files at once, where every other \
             tool here reads one path. Every record in every file under it is \
             matched against the criteria given: a sequence motif (IUPAC, both \
             strands, and a site spanning the origin is found on a record that \
             declares itself circular), an enzyme\'s site, a substring of the \
             name, a substring of the feature and annotation text, topology, \
             length, feature count. Set `absent` to invert the sequence \
             criterion and ask the opposite question -- which records do NOT \
             carry this site -- which is how a backbone still free of the \
             enzyme you mean to cut with gets found. Hit counts are exact \
             however few positions are listed, because `is this site unique \
             across my library` is answered by the count. A record that could \
             not be searched -- past the size cap, declaring a length and \
             carrying no bases, unreadable -- is reported as excluded, never \
             counted as a non-match, so `no hits` means searched-and-absent \
             rather than not-looked-at. IT WRITES NOTHING: `pl index` saves an \
             index and this will read one to go fast, but a folder without one \
             is searched from memory and nothing is left behind.",
            vec![
                ("folder", "string", "Path to the folder to search"),
                (
                    "motif",
                    "string",
                    "A sequence every match must contain; IUPAC codes allowed",
                ),
                (
                    "enzyme",
                    "string",
                    "An enzyme whose site every match must contain; the \
                     alternative to `motif`, not a second criterion",
                ),
                (
                    "name",
                    "string",
                    "Substring of the record name, case-insensitive",
                ),
                (
                    "text",
                    "string",
                    "Substring of the feature names, kinds, qualifiers and \
                     notes, case-insensitive",
                ),
                (
                    "topology",
                    "string",
                    "`circular`, `linear` or `undeclared`; what the record \
                     itself declares, never a guess",
                ),
                ("state", "string", states.as_str()),
                (
                    "min_length",
                    "integer",
                    "Shortest record to match, in bases",
                ),
                ("max_length", "integer", "Longest record to match, in bases"),
                ("min_features", "integer", "Fewest annotated features"),
                ("max_features", "integer", "Most annotated features"),
                (
                    "absent",
                    "boolean",
                    "Match the records WITHOUT the motif or enzyme site. \
                     Needs one of them: it inverts the sequence criterion and \
                     nothing else, and a record whose bases could not be read \
                     is not evidence of absence, so it is excluded rather than \
                     matched.",
                ),
                (
                    "max_depth",
                    "integer",
                    "How many directory levels to walk; default 32, and 0 \
                     reads only the files directly in the folder. A walk that \
                     stopped at the bound names every directory it did not \
                     enter.",
                ),
                (
                    "limit",
                    "integer",
                    "How many matching records to list; default 20, and the \
                     true total is stated either way",
                ),
            ],
            &["folder"],
        ),
        tool(
            "methods",
            "The methods paragraph for an operation, with its limits — generated \
             from the parameters the code actually uses.",
            vec![("topic", "string", topics.as_str())],
            &["topic"],
        ),
    ]
}

fn text_result(text: String) -> Value {
    obj(vec![(
        "content",
        arr(vec![obj(vec![("type", s("text")), ("text", s(text))])]),
    )])
}

/// A tool that failed, reported as a *result* with `isError`, not as a
/// JSON-RPC error.
///
/// The distinction is in the protocol and it matters: a JSON-RPC error means
/// the call was malformed, and clients often surface it as a broken server. "No
/// such file" is a perfectly well-formed call with a bad argument, and the
/// model should see it and correct itself.
fn tool_error(text: String) -> Value {
    obj(vec![
        (
            "content",
            arr(vec![obj(vec![("type", s("text")), ("text", s(text))])]),
        ),
        ("isError", Value::Bool(true)),
    ])
}

/// How many cut positions and fragment lengths one digest line lists.
const SHOWN: usize = 8;

/// What to append to a list of `n` things when only [`SHOWN`] of them are there.
///
/// `which` says *which* of them, because the two lists are ordered differently:
/// cut positions come back ascending, so the survivors are the first eight,
/// while fragments come back longest first, so they are the eight largest.
/// Empty when nothing was dropped, so a complete answer reads as one.
fn elided(n: usize, which: &str) -> String {
    if n > SHOWN {
        format!(" ({which} {SHOWN} of {n} shown)")
    } else {
        String::new()
    }
}

/// An argument the caller actually supplied, or `None`.
///
/// [`Value::as_i64`], [`Value::as_str`] and [`Value::as_bool`] each return
/// `None` for two different situations — the key was absent, and the key was
/// present holding the wrong JSON type — and `unwrap_or(default)` collapses
/// them. A client that sent `{"min_aa": "1000"}`, a number written as a string
/// and a routine tool-call artifact, therefore got the *default* threshold of
/// 30, and the reply named no threshold at all, so nothing in it could be
/// checked against what was asked for. Absent still means the default; present
/// and unreadable is a tool error the model can see and correct itself from.
///
/// An explicit `null` counts as absent, because that is what a client sends
/// for an optional field it has no value for; it carries no requested value
/// that could be lost.
fn supplied<'a>(a: &'a Value, key: &str) -> Option<&'a Value> {
    match a.get(key) {
        None | Some(Value::Null) => None,
        v => v,
    }
}

/// A string argument. Absent means `""`; the wrong type is refused.
fn text_arg(a: &Value, key: &str) -> Result<String, String> {
    match supplied(a, key) {
        None => Ok(String::new()),
        Some(v) => v
            .as_str()
            .map(str::to_string)
            .ok_or_else(|| format!("{key} must be a string, not {}", json::write(v))),
    }
}

/// A boolean argument, or `None` when it was not supplied.
fn flag_arg(a: &Value, key: &str) -> Result<Option<bool>, String> {
    match supplied(a, key) {
        None => Ok(None),
        Some(v) => v
            .as_bool()
            .map(Some)
            .ok_or_else(|| format!("{key} must be true or false, not {}", json::write(v))),
    }
}

/// A whole-number argument, or `None` when it was not supplied.
///
/// Refuses a fraction for the reason [`json`] gives — a caller who meant a
/// length and wrote `3.7` has made a mistake, and rounding it away hides that
/// — and refuses a magnitude past 2^53 for a second reason: beyond there a
/// `f64` no longer holds consecutive integers, so `{"min_aa": 1e19}` came back
/// as "no ORF of 9223372036854775807 aa or more", naming a threshold the
/// caller never sent.
/// A real-valued argument the caller supplied, bounded, or `None`.
///
/// The bound is a **positive** test — `is_finite() && (lo..=hi).contains(&v)` —
/// and never `!(v <= lo)`. NaN fails every comparison, so the negated form
/// lets it through: `pl design --na nan` parsed, failed `NaN > 0.0`, and
/// printed the 1 M salt number under a method line reading "0 mM Na+". The
/// same shape of guard protects every numeric option in the CLI, and this is
/// the server's copy of that rule.
///
/// Like [`whole_arg`], absent means the default while present-and-unreadable
/// is a tool error, because `as_f64` returns `None` for both and a client that
/// sends `{"agarose": "1.5"}` would otherwise silently get a 1.0% gel.
fn real_arg(a: &Value, key: &str, lo: f64, hi: f64) -> Result<Option<f64>, String> {
    let Some(v) = supplied(a, key) else {
        return Ok(None);
    };
    let n = v
        .as_f64()
        .ok_or_else(|| format!("{key} must be a number, not {}", json::write(v)))?;
    if !(n.is_finite() && (lo..=hi).contains(&n)) {
        return Err(format!("{key} {}: expected {lo} to {hi}", json::write(v)));
    }
    Ok(Some(n))
}

fn whole_arg(a: &Value, key: &str) -> Result<Option<i64>, String> {
    // Past this a `f64` cannot name a particular integer.
    const EXACT: f64 = 9_007_199_254_740_992.0;
    let Some(v) = supplied(a, key) else {
        return Ok(None);
    };
    let whole = || format!("{key} must be a whole number, not {}", json::write(v));
    let n = v.as_f64().ok_or_else(whole)?;
    if !n.is_finite() || n.abs() >= EXACT {
        return Err(format!(
            "{key} is out of range: {} is past the largest whole number this can name",
            json::write(v)
        ));
    }
    v.as_i64().map(Some).ok_or_else(whole)
}

/// Load record 1 of a file, together with what else the file held.
/// The read-only server's one filesystem door.
///
/// The path is untrusted: the assistant driving this server can be steered by
/// injected content. Refuse a non-regular file — a FIFO would hang,
/// `/dev/zero` would read forever — and cap the bytes actually read (not a stat
/// that a growing file outraces), the way `pl-scan` bounds the same risk.
///
/// **One door, not one per format.** [`load`] holds the only path this had
/// while every tool wanted a `Molecule`. `verify_clone` wants a chromatogram,
/// which `pl_fileio` does not parse, and reading it with a plain
/// `std::fs::read` would have been a second entrance with none of the checks
/// above on it — the tool that reads the *least* structured input getting the
/// *weakest* guard. Both callers come through here instead.
fn read_bytes(path: &str) -> Result<Vec<u8>, String> {
    const MAX_FILE: u64 = 512 * 1024 * 1024;
    let meta = std::fs::metadata(path).map_err(|e| format!("{path}: {e}"))?;
    if !meta.is_file() {
        return Err(format!("{path}: not a regular file"));
    }
    let file = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let mut data = Vec::new();
    file.take(MAX_FILE + 1)
        .read_to_end(&mut data)
        .map_err(|e| format!("{path}: {e}"))?;
    if data.len() as u64 > MAX_FILE {
        return Err(format!("{path}: exceeds the {MAX_FILE}-byte size limit"));
    }
    Ok(data)
}

/// Wall-clock nanoseconds, for stamping an in-memory scan.
///
/// Zero on a clock that cannot be read, which is what the CLI does too. The
/// stamp only ever decides how a *saved* index reports its own age, and this
/// server never saves one, so a missing clock costs nothing here.
fn now_ns() -> u128 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0)
}

/// Every record under a folder, read without writing anything.
///
/// The second filesystem door, and the only one that opens on a *folder*
/// rather than a file — so the "one door, not one per format" rule in
/// [`read_bytes`] is about per-file reads, and this is the other kind. It is
/// not the weaker entrance: the checks `read_bytes` performs by hand are the
/// ones `pl-scan` already performs for the CLI, and more of them. Per-file
/// byte cap, per-file base cap, a records-per-file cap, symlinks not followed
/// so a link back to an ancestor cannot make the walk unbounded, and a depth
/// bound that marks a truncated walk *incomplete* instead of letting it read
/// as a finished one.
///
/// **It never calls `pl_scan::save`.** `pl find` saves the index it built,
/// because a CLI run is a person asking for one; this server's documented
/// promise is that it cannot change a file, and `no_tool_can_write_anything`
/// enforces that promise by name. So the index is read and never written —
/// which also means a load failure is not the error it is for `pl find`. That
/// refuses a *newer* index because acting on one would overwrite work the
/// running build cannot reproduce; there is no write here for that refusal to
/// protect, so an index this build cannot read is simply not used and every
/// file is read instead. The returned flag says which happened, because
/// "1,098 rows reused" and "1,098 files read" cost very different amounts of
/// time and the caller is entitled to know which it paid.
fn scan_folder(
    root: &std::path::Path,
    max_depth: usize,
) -> (pl_index::codec::Library, pl_scan::ScanReport, bool) {
    let previous = pl_scan::cache_dir()
        .ok()
        .map(|d| pl_scan::index_path(&d, root))
        .and_then(|path| pl_scan::load(&path).ok().flatten());
    let used_index = previous.is_some();
    let opts = pl_scan::ScanOptions {
        walk: pl_scan::WalkOptions {
            max_depth,
            ..Default::default()
        },
        previous,
    };
    let (lib, report) = pl_scan::scan(root, now_ns(), &opts);
    (lib, report, used_index)
}

fn load(path: &str) -> Result<(pl_core::Molecule, pl_fileio::LoadReport), String> {
    let data = read_bytes(path)?;
    pl_fileio::load_with_report(&data)
        .map(|(m, _, r)| (m, r))
        .map_err(|e| format!("{path}: {e}"))
}

/// The opening line for a reply about a file that held more than one record.
///
/// [`load`] returns record 1 and every tool below then answers about it as
/// though it were the file. The [`pl_fileio::LoadReport`] was bound to `_`, so
/// a 3-record GenBank whose second record has three EcoRI sites came back as
/// "EcoRI: 1 cut(s)" with no record count and no warning — a statement true of
/// one record, handed over the process boundary as a fact about the file. The
/// CLI prints this on every matching verb (`note_first_record_only`), and the
/// checksum tool is the sharp case: an identity claim whose scope has to
/// travel with it. Empty when nothing was left behind, so a complete answer
/// reads as one.
fn first_record_only(report: &pl_fileio::LoadReport) -> Vec<String> {
    if report.truncated() {
        vec![format!(
            "note: this file holds {} records; everything below describes only the first",
            report.records
        )]
    } else {
        Vec::new()
    }
}

/// How long the molecule is and whether its ends join, in one clause —
/// `"5386 bp circular"` — hedged for the two shapes where that plain sentence
/// would be a lie.
///
/// **One function because there must be one sentence.** This three-way split
/// grew inside `read_molecule` and stayed there while it had one caller. It
/// acquired a second on 2026-08-13, when `annotate` began heading its reply
/// with the same fact (AUDIT-2026-08-13 #5 — a wrapped coordinate range is not
/// interpretable without the length and the topology to read it against). A
/// copy would have meant one tool on this server describing a UGENE annotation
/// track as "0 bp linear" while the other, three hundred lines away, called it
/// an annotation track and refused to name a topology — two answers to one
/// question, from one process, about one file.
///
/// The hedges are the function, not decoration on it:
///
/// * `Molecule::len` counts the bases actually present, and a GenBank record
///   may declare `5386 bp` on its LOCUS line and carry an empty `ORIGIN`. The
///   plain form called such a plasmid "0 bp" — a claim about the molecule made
///   out of a fact about the file, and exactly what the GC field on the same
///   `read_molecule` line refuses to do. `pl info` hedges this case, so this
///   has to as well.
/// * A standalone annotation track — features, no bases, no declared length,
///   and in the UGENE export this matches no topology word on the LOCUS line
///   either — was reported as "0 bp linear", asserting both a length its own
///   features contradict and a topology the file never gave. The span here is
///   inferred from the features and says so. [`pl_core::Topology`] has no
///   unknown state, which is precisely why this branch must not print one.
fn extent_of(m: &pl_core::Molecule) -> String {
    if m.sequence_absent() {
        format!(
            "{} bp DECLARED, but this file carries no bases, {}",
            m.span(),
            m.topology.as_str()
        )
    } else if m.is_annotation_track() {
        format!(
            "an annotation track: coordinates and no bases, spanning {} bp by its features",
            m.annotation_span()
        )
    } else {
        format!("{} bp {}", m.len(), m.topology.as_str())
    }
}

fn call(params: &Value) -> Result<Value, String> {
    let name = params
        .get("name")
        .and_then(Value::as_str)
        .ok_or("tools/call needs a name")?;
    let a = params.get("arguments").cloned().unwrap_or(Value::Null);
    // A bad argument is a *tool* error and not a protocol error — see
    // [`tool_error`] — so every `?` inside [`run`] lands here and is turned
    // into one, rather than telling the client the server itself is broken.
    Ok(run(name, &a).unwrap_or_else(tool_error))
}

fn run(name: &str, a: &Value) -> Result<Value, String> {
    Ok(match name {
        "read_molecule" => {
            let (m, report) = load(&text_arg(a, "path")?)?;
            let c = pl_core::Composition::of(&m.seq);
            let mut lines = first_record_only(&report);
            // Hedged, and hedged in [`extent_of`] rather than here, because
            // `annotate` prints the same clause and the two must not be able to
            // disagree about the same file. The reasons for each hedge — a
            // declared length with no bases, and a bases-less annotation track
            // with no topology to name — are written out there.
            let extent = extent_of(&m);
            lines.push(format!(
                "{extent}, GC {}, {} feature(s), {} primer(s)",
                // `None` when the molecule holds no unambiguous bases —
                // "0.0%" would be a claim about a sequence there is nothing
                // to say about.
                c.gc_percent()
                    .map(|g| format!("{g:.1}%"))
                    .unwrap_or_else(|| "unknown".into()),
                m.features.len(),
                m.primers.len()
            ));
            text_result(lines.join("\n"))
        }
        "digest" => {
            let path = text_arg(a, "path")?;
            let (m, report) = load(&path)?;
            // A digest of nothing is not "no cuts". `pl digest` exits with this
            // sentence and `pl_digest_json` returns it; this tool answered "no
            // cuts" for a record that declared 5386 bp and shipped none, which
            // reads as a fact about the plasmid rather than about the file.
            if m.seq.is_empty() {
                return Err(format!("{path}: no bases to digest"));
            }
            let wanted = text_arg(a, "enzymes")?;
            let names: Vec<&str> = wanted
                .split(',')
                .map(str::trim)
                .filter(|x| !x.is_empty())
                .collect();
            // Every requested name is resolved before anything is digested.
            // Filtering `digest_all`'s output by name meant a name the table
            // does not hold simply matched nothing, and the empty result came
            // back as "no cuts" — a claim about the molecule manufactured out
            // of a gap in the database, byte-identical to a true negative.
            // DpnI is the case that bites: GATC occurs in essentially every
            // plasmid, it is the standard post-PCR template-removal step, and
            // it is not among the 58. All the misses are named at once, so a
            // caller who mistyped three does not have to iterate three times.
            let unknown: Vec<&str> = names
                .iter()
                .copied()
                .filter(|n| pl_enzymes::by_name(n).is_none())
                .collect();
            if !unknown.is_empty() {
                return Err(format!(
                    "no enzyme named {} in the built-in set of {}",
                    unknown.join(", "),
                    pl_enzymes::ENZYMES.len()
                ));
            }
            let mut cuts = Vec::new();
            for d in pl_enzymes::digest_all(&m) {
                if !names.is_empty() && !names.iter().any(|n| n.eq_ignore_ascii_case(d.enzyme.name))
                {
                    continue;
                }
                if d.positions.is_empty() {
                    continue;
                }
                let f = d.fragments(m.len(), m.topology);
                // Both lists are capped, and a cap that does not say so is
                // the whole failure. `fragments` comes back largest first,
                // so the eight shown are the eight biggest bands and the
                // rest are invisible: an assistant asked what the gel will
                // look like reported eight bands for a digest that gives
                // thirteen. The CLI appends ", ..." past six positions and
                // heads its column "largest fragments"; nothing crossing
                // this process boundary may be less honest than the
                // terminal.
                cuts.push(format!(
                    "{}: {} cut(s) at {:?}{}, {} fragment(s) {:?}{}",
                    d.enzyme.name,
                    d.positions.len(),
                    &d.positions[..d.positions.len().min(SHOWN)],
                    elided(d.positions.len(), "first"),
                    f.len(),
                    &f[..f.len().min(SHOWN)],
                    elided(f.len(), "largest"),
                ));
            }
            // Only reachable now for names that resolved and genuinely did not
            // cut, which is the only thing this sentence can honestly mean.
            if cuts.is_empty() {
                cuts.push("no cuts".into());
            }
            let mut lines = first_record_only(&report);
            lines.extend(cuts);
            text_result(lines.join("\n"))
        }
        "plan_mutation" => {
            let (mol, report) = load(&text_arg(a, "file")?)?;
            // EVERY REFUSAL FROM HERE CARRIES THE RECORD COUNT. Ten of them
            // leave this arm, the success path put the note on at the end, and
            // so a three-record file asked about a residue answered `no CDS
            // feature, so there is no protein to change` -- a fact about record
            // 1 stated about the file, when record 2 may well annotate one. The
            // same shape as the `design_primers` refusal and the
            // `sequence_statistics` report, and the third time it has been
            // found here.
            //
            // The BODY is wrapped rather than each of the ten sites patched,
            // because patching sites fixes the ten that exist and leaves the
            // eleventh to be written without one. Everything this closure
            // returns as an error gets the note; nothing has to remember to add
            // it.
            let note = first_record_only(&report);
            let answer = (|| -> Result<Value, String> {
                let residue = a
                    .get("residue")
                    .and_then(|v| v.as_f64())
                    .ok_or("residue: which residue of the protein, counting from 1")?;
                if residue < 1.0 || residue.fract() != 0.0 {
                    return Err(format!("residue {residue}: a whole number from 1"));
                }
                let residue = residue as u64;
                let table = a
                    .get("table")
                    .and_then(|v| v.as_f64())
                    .map(|v| v as u8)
                    .unwrap_or(11);
                let fallback = pl_core::translate::table(table)
                    .ok_or_else(|| format!("table {table}: not an NCBI genetic code"))?;
                let window = a
                    .get("window")
                    .and_then(|v| v.as_f64())
                    .map(|v| v as u64)
                    .unwrap_or(5);

                let span = mol.span();
                let coding: Vec<(&pl_core::Feature, pl_sanger::consequence::Cds)> = mol
                    .features
                    .iter()
                    .filter_map(|f| pl_sanger::consequence::cds_of(f, span).map(|c| (f, c)))
                    .collect();
                if coding.is_empty() {
                    return Err("no CDS feature, so there is no protein to change".into());
                }
                let names = || {
                    coding
                        .iter()
                        .map(|(_, c)| c.name.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")
                };
                // Never chosen silently among several: `residue 45` means a
                // different thing in each gene, so a default would make the answer
                // depend on which one the asker happened to have in mind.
                let (feature, cds) = match a.get("cds").and_then(|v| v.as_str()) {
                    Some(want) => coding
                        .iter()
                        .find(|(_, c)| c.name.eq_ignore_ascii_case(want))
                        .ok_or_else(|| format!("cds {want:?}: this file annotates {}", names()))?,
                    None if coding.len() == 1 => &coding[0],
                    None => {
                        return Err(format!(
                            "cds: this file annotates {} coding regions ({})",
                            coding.len(),
                            names()
                        ))
                    }
                };
                let code = pl_sanger::consequence::code_of(feature, fallback);

                let reading = pl_sanger::consequence::coding_sequence(cds, &mol.seq)
                    .map_err(|e| format!("{}: {e}", cds.name))?;
                let protein = code.translate_cds(&reading);
                let to = match a.get("to").and_then(|v| v.as_str()) {
                    Some(v) => {
                        let b = v.as_bytes();
                        if b.len() != 1 {
                            return Err(format!("to {v:?}: one residue, as a single letter"));
                        }
                        b[0]
                    }
                    // Omitted means "keep what is there", which the engine reads as
                    // a recoding.
                    None => *protein.get((residue - 1) as usize).ok_or_else(|| {
                        format!(
                            "residue {residue} of a protein {} residues long",
                            protein.len()
                        )
                    })?,
                };

                let plan = pl_mutate::plan(&mol, cds, residue, to, &code)
                    .map_err(|e| format!("{}: {e}", cds.name))?;

                let mut l = first_record_only(&report);
                if plan.is_silent() {
                    l.push(format!(
                        "{}: recode residue {} of {} ({}) without changing the protein.",
                        plan.cds, plan.residue, plan.residues, plan.from as char
                    ));
                } else {
                    l.push(format!(
                        "{}: residue {} of {}, {} -> {}.",
                        plan.cds, plan.residue, plan.residues, plan.from as char, plan.to as char
                    ));
                }
                if plan.candidates.is_empty() {
                    l.push("No codon change produces that.".to_string());
                    return Ok(text_result(l.join("\n")));
                }
                l.push(String::new());
                for c in plan.candidates.iter().take(6) {
                    l.push(format!(
                        "{} -> {} at {} ({} base(s), {}{}, {:.1} per 1000){}",
                        String::from_utf8_lossy(&c.from),
                        String::from_utf8_lossy(&c.to),
                        c.edits
                            .iter()
                            .map(|e| format!(
                                "{}{}>{}",
                                e.at,
                                String::from_utf8_lossy(&e.reference),
                                String::from_utf8_lossy(&e.query)
                            ))
                            .collect::<Vec<_>>()
                            .join(" "),
                        c.swaps,
                        c.effect.as_str(),
                        match c.rscu {
                            Some(r) => format!(", RSCU {r:.2}"),
                            None => String::new(),
                        },
                        c.per_thousand,
                        if c.delivers(plan.to) {
                            String::new()
                        } else {
                            format!(
                                " -- DOES NOT give {}: {}",
                                plan.to as char,
                                match c.residue_after {
                                    Some(r) => format!("the residue reads {}", r as char),
                                    None => "the protein no longer reaches it".into(),
                                }
                            )
                        }
                    ));
                    for s in pl_mutate::screen::screens(&mol, cds, c, window, code)
                        .iter()
                        .take(1)
                    {
                        let sites = s
                            .clean()
                            .map(|m| m.describe())
                            .collect::<Vec<_>>()
                            .join("; ");
                        l.push(match s.recoded {
                            None => format!("    screen: {sites} -- no extra bases needed"),
                            Some((r, from, to)) => format!(
                            "    screen: {sites}, with residue {r} recoded {} -> {} ({} bp apart)",
                            String::from_utf8_lossy(&from),
                            String::from_utf8_lossy(&to),
                            s.reach
                        ),
                        });
                    }
                }
                l.push(String::new());
                l.push(format!(
                    "Codon preference measured over {} codon(s) of this molecule's own CDSs. \
                 Nothing was written.",
                    plan.counted
                ));
                Ok(text_result(l.join("\n")))
            })();
            answer.map_err(|e| {
                if note.is_empty() {
                    e
                } else {
                    format!("{}\n{e}", note.join("\n"))
                }
            })?
        }
        "compare_molecules" => {
            let (refm, ref_report) = load(&text_arg(a, "reference")?)?;
            let (qm, q_report) = load(&text_arg(a, "query")?)?;
            if refm.seq.is_empty() || qm.seq.is_empty() {
                return Err("one of these molecules has no sequence".into());
            }
            let table = a
                .get("table")
                .and_then(|v| v.as_f64())
                .map(|v| v as u8)
                .unwrap_or(11);
            let fallback = pl_core::translate::table(table)
                .ok_or_else(|| format!("table {table}: not an NCBI genetic code"))?;
            let circular = match a.get("circular").and_then(|v| v.as_str()) {
                Some("true") => true,
                Some("false") => false,
                Some(other) => return Err(format!("circular {other:?}: expected true or false")),
                None => refm.topology.is_circular(),
            };

            let mut l = first_record_only(&ref_report);
            l.extend(first_record_only(&q_report));
            let p = pl_sanger::Params::default();
            let n = refm.seq.len() as u64;
            match pl_sanger::compare_reporting(&qm.seq, &[], &refm.seq, circular, &p) {
                // Not an error: "these are not the same molecule" is an answer,
                // and `Unplaced` keeps it apart from "this pair is too large to
                // align", which is an answer about a limit.
                Err(e) => l.push(e.to_string()),
                Ok(r) => {
                    l.push(format!(
                        "{} bp vs {} bp, {} strand, {:.2}% identity over {} aligned column(s)",
                        refm.seq.len(),
                        qm.seq.len(),
                        if r.reversed { "reverse" } else { "forward" },
                        r.identity * 100.0,
                        r.alignment.ops.len()
                    ));
                    if !r.reversed && r.covered.0 != 1 {
                        l.push(format!(
                            "The query's first base is reference base {}.",
                            r.covered.0
                        ));
                    }
                    let changes = pl_sanger::consequence::merge(&r.discrepancies, n);
                    if changes.is_empty() {
                        l.push(
                            if refm.seq.len() == qm.seq.len() && r.covered.0 != 1 && !r.reversed {
                                "Identical -- the same sequence written from a different origin."
                                    .to_string()
                            } else {
                                "Identical.".to_string()
                            },
                        );
                    } else {
                        l.push(format!("{} difference(s):", changes.len()));
                        for c in changes.iter().take(200) {
                            let show = |b: &[u8]| -> String {
                                if b.is_empty() {
                                    "-".into()
                                } else if b.len() <= 20 {
                                    String::from_utf8_lossy(&b.to_ascii_uppercase()).into_owned()
                                } else {
                                    format!("{} bases", b.len())
                                }
                            };
                            l.push(format!(
                                "  {} {} -> {} ({})",
                                c.at,
                                show(&c.reference),
                                show(&c.query),
                                match c.kind {
                                    pl_sanger::Op::Mismatch => "substitution".to_string(),
                                    pl_sanger::Op::Deletion =>
                                        format!("deletion of {} bp", c.reference.len()),
                                    pl_sanger::Op::Insertion =>
                                        format!("insertion of {} bp", c.query.len()),
                                    pl_sanger::Op::Match => "match".to_string(),
                                }
                            ));
                            for v in pl_sanger::consequence::effects(
                                &refm,
                                std::slice::from_ref(c),
                                fallback,
                            ) {
                                l.push(format!("    in {}: {}", v.cds, v.describe()));
                            }
                        }
                        if changes.len() > 200 {
                            l.push(format!("  ... and {} more", changes.len() - 200));
                        }
                        // Whether the proteins survive is the question the bases
                        // are a proxy for, so it is stated either way -- an
                        // unsaid "nothing broke" is indistinguishable from an
                        // unasked question.
                        let all = pl_sanger::consequence::effects(&refm, &changes, fallback);
                        let broken: Vec<&pl_sanger::consequence::Consequence> =
                            all.iter().filter(|v| v.effect.is_damaging()).collect();
                        if !refm
                            .features
                            .iter()
                            .any(|f| pl_sanger::consequence::cds_of(f, n).is_some())
                        {
                            l.push(
                                "No CDS is annotated in the reference, so nothing is said here \
                                 about proteins."
                                    .to_string(),
                            );
                        } else if broken.is_empty() {
                            l.push("No annotated protein is altered.".to_string());
                        } else {
                            l.push("With every difference applied together:".to_string());
                            for v in broken {
                                l.push(format!("  {}: {}", v.cds, v.describe()));
                            }
                        }
                    }
                }
            }
            text_result(l.join("\n"))
        }
        "sequence_statistics" => {
            // A protein first, because `residues` needs no file and a caller
            // that gave both most likely means the chain it just pasted.
            let residues = a
                .get("residues")
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string();
            if !residues.is_empty() {
                let p = pl_seqstat::protein::ProteinStats::of(residues.as_bytes());
                let mut l = vec![format!("{} residue(s)", p.length)];
                if p.internal_stops() > 0 {
                    l.push(format!(
                        "{} INTERNAL stop codon(s) -- the reading is interrupted, so \
                         everything below describes a protein that is not made",
                        p.internal_stops()
                    ));
                }
                if p.trailing_stop {
                    l.push("Ends in a stop codon, as a complete CDS should.".to_string());
                }
                let mass = |m: &pl_seqstat::protein::Mass, what: &str| {
                    if m.complete() {
                        format!("{what}: {:.2} Da", m.daltons)
                    } else {
                        format!(
                            "{what}: at least {:.2} Da ({} residue(s) have no measured mass)",
                            m.daltons, m.unweighed
                        )
                    }
                };
                l.push(mass(&p.average, "Average mass"));
                l.push(mass(&p.monoisotopic, "Monoisotopic mass"));
                if let Some(pi) = p.pi {
                    l.push(if pi.at_bound {
                        format!(
                            "Isoelectric point: beyond {:.2} -- outside the pH {:.2}..{:.2} searched",
                            pi.ph,
                            pl_seqstat::protein::PI_MIN,
                            pl_seqstat::protein::PI_MAX
                        )
                    } else {
                        format!("Isoelectric point: {:.2}", pi.ph)
                    });
                }
                let e = &p.extinction;
                l.push(format!(
                    "Extinction at 280 nm: {:.0} /M/cm reduced, {:.0} with cystines (W {}, Y {}, C {})",
                    e.reduced, e.cystine, e.trp, e.tyr, e.cys
                ));
                match e.a280(&p.average, false) {
                    Some(v) => l.push(format!("A280 of 1 g/L: {v:.3}")),
                    None => l.push(
                        "A280: not measurable -- no tryptophan, tyrosine or cystine".to_string(),
                    ),
                }
                if let Some(g) = &p.gravy {
                    l.push(if g.n == p.length {
                        format!("GRAVY: {:.3}", g.value)
                    } else {
                        format!(
                            "GRAVY: {:.3} over {} of {} residues",
                            g.value, g.n, p.length
                        )
                    });
                }
                if let Some(v) = p.aliphatic_index {
                    l.push(format!("Aliphatic index: {v:.2}"));
                }
                match p.instability {
                    Some(v) => l.push(format!(
                        "Instability index: {v:.2} ({})",
                        if v < 40.0 {
                            "predicted stable"
                        } else {
                            "predicted unstable"
                        }
                    )),
                    None => l.push(
                        "Instability index: not computed -- the chain holds a residue the 1990 \
                         survey did not measure, and a missing weight would read as stabilising"
                            .to_string(),
                    ),
                }
                return Ok(text_result(l.join("\n")));
            }

            let (m, report) = load(&text_arg(a, "path")?)?;
            let id = whole_arg(a, "table")?.unwrap_or(1);
            let Some(code) = u8::try_from(id).ok().and_then(pl_core::translate::table) else {
                return Err(format!("no NCBI code {id}"));
            };
            let seq = &m.seq[..];
            let c = pl_seqstat::compose::Composition::of(seq);
            // The report was bound to `_report` here and this arm alone said
            // nothing about a multi-record file, so a 3-record FASTA came back
            // as "60 bp, GC 3.33%" -- a composition for record 1 presented as
            // the composition of the file.
            let mut l = first_record_only(&report);
            l.push(format!("{} bp", c.length));
            for b in *b"ACGT" {
                l.push(format!("{}: {}", b as char, c.count(b)));
            }
            match c.gc() {
                Some(g) => l.push(format!(
                    "GC: {:.2}% over {} base(s){}",
                    g.percent(),
                    g.over,
                    if g.excluded > 0 {
                        format!(", {} of unknown identity excluded", g.excluded)
                    } else {
                        String::new()
                    }
                )),
                None => l.push("GC: no base of known identity".to_string()),
            }
            // CODONS COME FROM THE CDS FEATURES, NOT FROM THE BASES.
            //
            // Reading a whole plasmid from base 1 in frame 0 treats promoters,
            // the origin and every intergenic base as codons, and reports a
            // table for a frame that encodes nothing. Each CDS is counted in
            // its own frame and the counts summed -- joining them first would
            // let one ragged annotation shift every CDS after it.
            //
            // Through `coding_parts` rather than a loop here, because the loop
            // that used to be here read the strand and not `/codon_start`, so
            // a CDS the file says begins at base 2 of its region was counted
            // from base 1 and every codon of it came out one base out of
            // frame.
            let (parts, _unreadable) = pl_sanger::consequence::coding_parts(&m);

            l.push(String::new());
            if parts.is_empty() {
                l.push(
                    "No CDS feature, so there is no frame to count codons in. GC3 and codon \
                     usage are reported only over annotated coding sequence."
                        .to_string(),
                );
            } else {
                let mut third_gc = 0u64;
                let mut third_n = 0u64;
                for part in &parts {
                    if let Some(g3) = pl_seqstat::compose::gc3(part, true) {
                        third_gc += (g3.fraction * g3.over as f64).round() as u64;
                        third_n += g3.over;
                    }
                }
                if third_n > 0 {
                    l.push(format!(
                        "GC3 (third codon positions, over {} CDS feature(s)): {:.2}% over {third_n}",
                        parts.len(),
                        100.0 * third_gc as f64 / third_n as f64
                    ));
                }
                let u = pl_seqstat::codon::CodonUsage::of_parts(&parts, code);
                l.push(format!(
                    "Codon usage under table {} ({}): {} codon(s) counted over {} CDS feature(s)",
                    code.id,
                    code.name(),
                    u.counted,
                    parts.len()
                ));
                let avoided: Vec<String> = u
                    .least_used(code, 2)
                    .into_iter()
                    .filter(|r| r.rscu.unwrap_or(1.0) < 0.5)
                    .take(6)
                    .map(|r| {
                        format!(
                            "{} ({}) RSCU {:.2}",
                            String::from_utf8_lossy(&r.codon),
                            r.residue as char,
                            r.rscu.unwrap_or(0.0)
                        )
                    })
                    .collect();
                if avoided.is_empty() {
                    l.push("No synonymous codon is strongly avoided.".to_string());
                } else {
                    l.push(format!(
                        "Least used, relative to even usage: {}",
                        avoided.join("; ")
                    ));
                    l.push(
                        "What a host makes of these is not modelled here -- no reference set ships."
                            .to_string(),
                    );
                }
            }

            let runs = pl_seqstat::repeats::homopolymer_runs(seq, 8);
            let found = pl_seqstat::repeats::repeats(seq, 20, 2_000_000);
            let direct = found
                .repeats
                .iter()
                .filter(|r| r.kind == pl_seqstat::repeats::Kind::Direct)
                .count();
            l.push(String::new());
            l.push(format!(
                "{} homopolymer run(s) of 8 bp or more; {} direct and {} inverted repeat(s) of 20 bp or more{}",
                runs.len(),
                direct,
                found.repeats.len() - direct,
                if found.capped { " (search hit its budget)" } else { "" }
            ));
            for r in found.repeats.iter().take(5) {
                l.push(format!(
                    "  {} {} and {}, {} bp",
                    if r.kind == pl_seqstat::repeats::Kind::Direct {
                        "direct  "
                    } else {
                        "inverted"
                    },
                    r.first + 1,
                    r.second + 1,
                    r.length
                ));
            }
            text_result(l.join("\n"))
        }
        "melting_temperature" => {
            let m = pl_thermo::Method::default();
            let mut lines = vec![format!("Method: {}", m.describe())];
            for o in text_arg(a, "oligos")?
                .split(',')
                .map(str::trim)
                .filter(|x| !x.is_empty())
            {
                match pl_thermo::tm(o.as_bytes(), &m) {
                    Ok(t) => lines.push(format!("{o}  {:.1} C  ({} nt)", t.tm, o.len())),
                    Err(e) => lines.push(format!("{o}  cannot be computed: {e:?}")),
                }
            }
            text_result(lines.join("\n"))
        }
        "open_reading_frames" => {
            let (m, report) = load(&text_arg(a, "path")?)?;
            // Checked *before* it is narrowed, and reported as the caller
            // wrote it.
            //
            // `as u8` on the way in truncated to the low byte, so a request
            // for table 267 silently became table 11 and -243 became 13 —
            // both real NCBI codes, so the guard below never fired and the
            // ORFs came back computed under a genetic code nobody asked
            // for. Table 300 did reach the error, and named 44.
            //
            // `whole_arg` rather than `as_i64().unwrap_or(11)` because that
            // also read `{"table": "2"}` as "no table was given".
            let id = whole_arg(a, "table")?.unwrap_or(11);
            let Some(code) = u8::try_from(id).ok().and_then(pl_core::translate::table) else {
                return Err(format!("no NCBI code {id}"));
            };
            // Likewise: `-1 as usize` is 18,446,744,073,709,551,615, which
            // no ORF can reach, and the reply was then byte-identical to a
            // molecule that genuinely has no ORF at the threshold asked
            // for.
            let want = whole_arg(a, "min_aa")?.unwrap_or(30);
            let Ok(min_aa) = usize::try_from(want) else {
                return Err(format!("min_aa must be zero or more, not {want}"));
            };
            let p = pl_core::orf::Params {
                min_aa,
                ..Default::default()
            };
            let orfs = pl_core::orf::find_orfs(&m.seq, code, m.topology.is_circular(), &p);
            let mut lines = first_record_only(&report);
            // The threshold rides on the header rather than only on the empty
            // branch below. It used to appear in one line that fires only when
            // nothing was found, so a reply that *did* list ORFs named no
            // threshold anywhere and a caller could not tell the one they asked
            // for from a default that had been substituted for it.
            lines.push(format!("table {id} — {}, min {min_aa} aa", code.name()));
            // The empty case is a result, not the absence of one. Without
            // this line the whole reply was the table header, which an
            // assistant reads as "this plasmid has no open reading frames"
            // — a claim about the molecule rather than about the threshold.
            // The CLI prints it; a hedge that does not survive the process
            // boundary is lost exactly where it matters most.
            if orfs.is_empty() {
                lines.push(format!("no ORF of {min_aa} aa or more"));
            }
            for o in orfs.iter().take(40) {
                // `start..end` is the ORF's extent only while `laps` is zero.
                // A 33-base ORF on a 19 bp circle reports start 5, end 18 — an
                // inclusive range of 14 bases, with start < end so nothing
                // looks wrong — and a reader who slices those coordinates gets
                // 14 bases of the wrong sequence. `Orf::bases` is always the
                // length, and printing it is the only way it survives into a
                // reader that cannot inspect the struct.
                lines.push(format!(
                    "{}..{} {} {} aa, {} bp, starts {}{}",
                    o.start,
                    o.end,
                    if o.strand == pl_core::Strand::Reverse {
                        "-"
                    } else {
                        "+"
                    },
                    o.aa_len,
                    o.bases(),
                    String::from_utf8_lossy(&o.start_codon),
                    if o.laps > 0 {
                        format!(
                            " (crosses origin, and wraps the whole molecule {} more time(s) — \
                             the range above is {} whole lap(s) short of the ORF)",
                            o.laps, o.laps
                        )
                    } else if o.wrapped {
                        " (crosses origin)".to_string()
                    } else {
                        String::new()
                    }
                ));
            }
            if orfs.len() > 40 {
                lines.push(format!("... and {} more", orfs.len() - 40));
            }
            if !code.is_stop(b"TGA") {
                lines.push(format!(
                    "note: table {id} reads TGA as an amino acid, not a stop"
                ));
            }
            text_result(lines.join("\n"))
        }
        "checksum" => {
            let (m, report) = load(&text_arg(a, "path")?)?;
            // SEGUID is defined over unambiguous *uppercase* DNA, and NCBI
            // writes `ORIGIN` in lowercase. `Molecule::seq` is case-preserved,
            // so the raw bytes went straight to the algorithm and a stock
            // GenBank download came back as `NotInAlphabet('g')` — an error
            // about the file's letter case, reported as though the molecule had
            // no checksum. The CLI upper-cases and says that it did.
            let seq = String::from_utf8_lossy(&m.seq).to_uppercase();
            let lower = m.seq.iter().filter(|b| b.is_ascii_lowercase()).count();
            let rc =
                String::from_utf8_lossy(&pl_core::reverse_complement(seq.as_bytes())).into_owned();
            // The *duplex* checksum is the identity claim, and it is the one
            // this tool's description promises: the same however the molecule
            // was rotated or whichever strand was written first. `lsseguid` is
            // neither — it covers one strand — so two files holding the same
            // linear duplex, one written as the reverse complement of the
            // other, used to get different checksums from a tool whose
            // description says they cannot. FASTA declares no topology and
            // loads as linear, so that was the branch the commonest input took.
            // `ldseguid` is what `pl checksum` prints for the linear case, and
            // its preconditions hold here by construction because `rc` is the
            // reverse complement of `seq`.
            let duplex = if m.topology.is_circular() {
                pl_core::cdseguid(&seq, &rc)
            } else {
                pl_core::ldseguid(&seq, &rc)
            };
            match duplex {
                Ok(x) => {
                    let mut lines = first_record_only(&report);
                    if lower > 0 {
                        lines.push(format!(
                            "note: {lower} lowercase base(s) upper-cased for the checksum"
                        ));
                    }
                    // No `"cdseguid: "` prefix in front of it: the SEGUID
                    // string already carries its own, and formatting a second
                    // one produced "lsseguid: lsseguid=…".
                    lines.push(x);
                    // Still offered, and hedged exactly as the terminal hedges
                    // it, because it identifies one strand and not the molecule.
                    match pl_core::lsseguid(&seq) {
                        Ok(v) => lines.push(format!("{v}   (this strand alone)")),
                        Err(e) => lines.push(format!("lsseguid: {e}")),
                    }
                    text_result(lines.join("\n"))
                }
                // A checksum over a sequence with a character the algorithm
                // does not define is not a checksum, and returning one
                // anyway is how two different molecules come to look equal.
                Err(e) => return Err(format!("no checksum for this sequence: {e}")),
            }
        }
        "annotate" => {
            let (m, report) = load(&text_arg(a, "path")?)?;
            let (all, _) = pl_features::Db::builtin();
            let proposed = flag_arg(a, "include_proposed")?.unwrap_or(false);
            let db = if proposed {
                all.clone()
            } else {
                all.reviewed()
            };
            let mut note = first_record_only(&report);
            // The molecule the coordinates below are coordinates *in*, said
            // once, at the head, before any of them.
            //
            // `pl annotate` heads its hit list with `{path}  {n} bp
            // circular|linear` (bins/pl/src/main.rs) and this tool's only
            // preamble was `first_record_only`, which is empty for the ordinary
            // single-record file. So the reply for an origin-spanning feature
            // was the bare pair `681..80` with no length and no topology, and
            // an assistant handed that cannot reconstruct the wrap even by
            // arithmetic: on a linear molecule `681..80` is a malformed range,
            // on an 800 bp circle it is a 200-base arc, and nothing in the
            // reply distinguished the two.
            //
            // The convention sentence rides along on the circular branch only.
            // On a linear molecule `start > end` is not a wrap but an error,
            // and printing the rule there would teach a reader to read a bug as
            // a feature.
            let mut head = extent_of(&m);
            if m.topology.is_circular() {
                head.push_str(
                    ". A range below whose start is greater than its end runs \
                     across base 1",
                );
            }
            note.push(head);
            if db.records.is_empty() {
                // The caveat has to survive the process boundary. An
                // assistant repeats what it is handed, so "nothing found"
                // without the reason would be read as "this plasmid has no
                // known features".
                let mut lines = note;
                lines.push(format!(
                    "Nothing was searched: {} of {} database records have been \
                     reviewed by a named curator. The rest were assembled by \
                     machine from public sources and are not used by default. \
                     Set include_proposed to search them, and treat anything \
                     found as a suggestion to check against its cited accession.",
                    all.reviewed().records.len(),
                    all.records.len()
                ));
                return Ok(text_result(lines.join("\n")));
            }
            let ann = pl_features::annotate::Annotator::new(
                &db,
                pl_features::annotate::Config::default(),
            );
            let found = ann.annotate(&m);
            let mut lines: Vec<String> = note;
            lines.extend(found.iter().map(|f| {
                // Every qualifier the terminal prints, or the qualifier is lost
                // exactly where it matters most.
                //
                // `pl annotate` appends "  fragment", "  via protein" and
                // "  crosses origin" to its hit lines; only the first of the
                // three survived into this reply, and `wraps_origin` was read
                // nowhere in this crate at all. The cost is not cosmetic,
                // because `wraps_origin` is the only thing that makes the
                // coordinates legible: `Annotation` guarantees `start > end`
                // exactly when it is set. `annotate.rs`'s own fixture measures
                // the shape — an 800 bp circle carrying a 200 bp record across
                // base 1 reports `681..80` — and an assistant handed that
                // either relays "681 to 80" or silently normalises it to
                // "80..681", the only reading that parses as an interval, and
                // that arc holds none of the 200 bases the feature occupies.
                // Someone then orders sequencing primers against it.
                // `via_protein` is milder and still a real claim: a hit found
                // only by translation says the nucleotides were rewritten,
                // which is what a user needs to know before designing a probe
                // or an allele-specific primer against the coordinates.
                //
                // Second sweep of this file for this one class, and the fourth
                // instance of it: AUDIT-2026-07-28 #67 (the digest fragment
                // cap), #68 and #89 (the ORF table and the ORF threshold) were
                // all "a hedge the CLI prints that does not survive the process
                // boundary", and the `annotate` suffix flags were simply
                // missed. One flag is still missed on purpose and named here
                // rather than left to be rediscovered:
                // `Annotation::fusion_orf`, the ORF a peptide part was admitted
                // on, which `pl annotate` prints on a continuation line. It is
                // outside AUDIT-2026-08-13 #5's stated fix and has no test on
                // this surface yet; do not read its absence below as evidence
                // that nothing needs it.
                //
                // Accumulated rather than formatted inline so the order is
                // fixed in one place and matches the CLI's, and so a fourth
                // qualifier is one statement rather than another `{}` counted
                // off against a widening argument list.
                let mut hedges = String::new();
                if f.is_fragment {
                    hedges.push_str(", fragment");
                }
                if f.via_protein {
                    hedges.push_str(", via protein");
                }
                if f.wraps_origin {
                    hedges.push_str(", crosses origin");
                }
                format!(
                    "{}..{} {} {} — {:.1}% identity, {:.0}% coverage{hedges}",
                    f.start,
                    f.end,
                    if f.strand == pl_core::Strand::Reverse {
                        "-"
                    } else {
                        "+"
                    },
                    db.records[f.record].name,
                    f.identity * 100.0,
                    f.coverage * 100.0,
                )
            }));
            if found.is_empty() {
                lines.push("nothing found".into());
                // The same caveat as the empty-database branch above, for the
                // same reason, and it has to be in both places: that branch
                // only fires when NOTHING is reviewed, so signing the table off
                // on 2026-07-28 silenced it and left a bare "nothing found"
                // crossing the boundary. An assistant repeats what it is
                // handed, and "nothing found" out of an 84-record database gets
                // relayed as "this plasmid has no known features" — a claim
                // about the molecule made out of a fact about the database.
                // The count is the bound on what the answer can mean.
                lines.push(format!(
                    "This means none of the {} curated record(s) searched were \
                     found — not that the molecule has no known features. The \
                     database is deliberately small and is not comprehensive.",
                    db.records.len()
                ));
            }
            if proposed {
                lines.push(
                    "These come from records no human has reviewed. Check each \
                     against its source before treating it as an identification."
                        .into(),
                );
            }
            text_result(lines.join("\n"))
        }
        "design_primers" => {
            let path = text_arg(a, "path")?;
            let (m, report) = load(&path)?;
            let text = text_arg(a, "region")?;
            // Spelled exactly as `pl design --region` spells it. Two spellings
            // of one coordinate pair is how a caller ends up unable to
            // reproduce their own primer pair.
            let (rs, re) = text
                .split_once("..")
                .ok_or_else(|| format!("region {text:?}: expected A..B"))?;
            let parse = |s: &str| -> Result<u64, String> {
                s.trim()
                    .parse::<u64>()
                    .map_err(|e| format!("region {text:?}: {e}"))
            };
            let region = pl_design::Region::new(parse(rs)?, parse(re)?);

            let mut c = pl_design::Constraints::default();
            match text_arg(a, "mode")?.as_str() {
                "" | "contain" => {}
                "within" => c.mode = pl_design::Mode::Within,
                other => return Err(format!("mode {other:?}: expected contain or within")),
            }
            // Every numeric argument goes through `whole_arg`, which refuses a
            // fraction and a magnitude past 2^53 rather than rounding — the
            // reason is written at the helper. The bounds here are `pl
            // design`'s own: `--max` is 1..200 there and a `max_pairs` of zero
            // would report a successful design with no pairs in it.
            if let Some(v) = whole_arg(a, "flank")? {
                c.flank = u64::try_from(v).map_err(|_| format!("flank cannot be {v}"))?;
            }
            if let Some(v) = whole_arg(a, "max_pairs")? {
                if !(1..=200).contains(&v) {
                    return Err(format!("max_pairs must be 1 to 200, not {v}"));
                }
                c.max_pairs = v as usize;
            }
            let product = text_arg(a, "product")?;
            if !product.is_empty() {
                let (lo, hi) = product
                    .split_once("..")
                    .ok_or_else(|| format!("product {product:?}: expected MIN..MAX"))?;
                let parse = |s: &str| -> Result<u64, String> {
                    s.trim()
                        .parse::<u64>()
                        .map_err(|e| format!("product {product:?}: {e}"))
                };
                c.product_min = parse(lo)?;
                c.product_max = parse(hi)?;
                if c.product_min > c.product_max {
                    return Err(format!(
                        "product {product:?}: the minimum is above the maximum"
                    ));
                }
            }
            // Resolved before anything is designed, and named when the table
            // does not hold it. An unresolved name that simply added no tail
            // would report a plain pair as though the site were in it — the
            // `digest` arm above records what that costs.
            for (key, slot) in [("add_5", 0usize), ("add_3", 1usize)] {
                let name = text_arg(a, key)?;
                if name.is_empty() {
                    continue;
                }
                let e = pl_enzymes::by_name(&name).ok_or_else(|| {
                    format!(
                        "{key} {name:?}: not in the shipped table of {} enzymes",
                        pl_enzymes::ENZYMES.len()
                    )
                })?;
                let spec = pl_design::params::Tailspec {
                    enzyme: e,
                    spacer: Vec::new(),
                };
                if slot == 0 {
                    c.tail_five = Some(spec);
                } else {
                    c.tail_three = Some(spec);
                }
            }
            if flag_arg(a, "skip_specificity")?.unwrap_or(false) {
                c.specificity = false;
            }

            // `design_molecule` rather than `design`, because the two files
            // that carry no bases — an annotation track, and a record that
            // declares a length and ships none — are refused there in their own
            // terms. `Report::text` is the renderer `pl design` prints, so the
            // constraints, the Tm model, the attrition tally and every warning
            // reach the caller as one block rather than being summarised here
            // into a second, shorter, drifting account of the same run.
            let r = match pl_design::design_molecule(&m, region, &c) {
                Ok(r) => r,
                // A REFUSAL IS AN ANSWER, and it carries the same
                // qualifications the success does. This was `map_err(|e|
                // e.to_string())?`, and `?` leaves before the note below is
                // added: "no primer meets these constraints", with its whole
                // attrition tally, came back about a 3-record file having
                // searched only record 1, with nothing saying so. The success
                // path said so all along, which is the worst version -- the
                // qualification appears exactly when the news is good.
                Err(e) => {
                    let mut lines = first_record_only(&report);
                    lines.push(e.to_string());
                    return Err(lines.join("\n"));
                }
            };
            let mut lines = first_record_only(&report);
            lines.push(r.text(&path));
            text_result(lines.join("\n"))
        }
        "verify_clone" => {
            let ref_path = text_arg(a, "reference")?;
            if ref_path.is_empty() {
                return Err("give a reference file".into());
            }
            let (ref_mol, ref_report) = load(&ref_path)?;
            if ref_mol.seq.is_empty() {
                return Err(format!("{ref_path}: no bases to compare against"));
            }
            let circular = ref_mol.topology.is_circular();

            let mut p = pl_sanger::Params::default();
            if let Some(v) = whole_arg(a, "min_quality")? {
                p.min_quality =
                    u8::try_from(v).map_err(|_| format!("min_quality must be 0 to 93, not {v}"))?;
                if p.min_quality > 93 {
                    return Err(format!("min_quality must be 0 to 93, not {v}"));
                }
            }
            let id = whole_arg(a, "table")?.unwrap_or(11);
            let Some(fallback) = u8::try_from(id).ok().and_then(pl_core::translate::table) else {
                return Err(format!("no NCBI code {id}"));
            };
            let show_all = flag_arg(a, "all")?.unwrap_or(false);

            // Reads: chromatograms on disk, bases given directly, or both.
            // `quality_dropped` is carried per read because it is the only
            // thing that distinguishes a damaged `.ab1` from a control that
            // genuinely carries no scores — see `pl_sanger::quality_absence`.
            struct Read {
                name: String,
                seq: Vec<u8>,
                qual: Vec<u8>,
                quality_dropped: bool,
                /// Is there a file behind these bases at all?
                ///
                /// `quality_absence` names one, correctly, because both of the
                /// cases it separates are properties of a file. Bases handed
                /// over in the call are neither case: there is no `PCON2` to
                /// be absent and none to have been lost, so printing "no
                /// quality values in this file" about them names a file that
                /// does not exist.
                from_file: bool,
            }
            let mut reads: Vec<Read> = Vec::new();
            for path in text_arg(a, "reads")?
                .split(',')
                .map(str::trim)
                .filter(|x| !x.is_empty())
            {
                let data = read_bytes(path)?;
                let t = pl_abif::parse(&data).map_err(|e| format!("{path}: {e}"))?;
                reads.push(Read {
                    name: path.to_string(),
                    seq: t.sequence.clone(),
                    qual: t.quality.clone(),
                    quality_dropped: t.quality_was_dropped(),
                    from_file: true,
                });
            }
            for bases in text_arg(a, "read_sequence")?
                .split(',')
                .map(str::trim)
                .filter(|x| !x.is_empty())
            {
                reads.push(Read {
                    name: format!("<read_sequence {}nt>", bases.len()),
                    seq: bases.as_bytes().to_vec(),
                    qual: Vec::new(),
                    // Bases given directly have no file behind them, so there
                    // is nothing that could have been lost.
                    quality_dropped: false,
                    from_file: false,
                });
            }
            if reads.is_empty() {
                return Err("give `reads` (.ab1 paths) or `read_sequence` (bases)".into());
            }

            let mut lines = first_record_only(&ref_report);
            lines.push(format!(
                "reference {ref_path}, {} bp {}",
                ref_mol.seq.len(),
                if circular { "circular" } else { "linear" }
            ));
            // Counted apart, because a read that placed nothing is not a
            // difference: `pl sanger` shared one accumulator between the two
            // and reported a base difference for a read where zero bases were
            // ever compared, which reads as a mutation in the clone.
            let mut undismissible = 0usize;
            let mut unplaced = 0usize;
            for rd in &reads {
                lines.push(String::new());
                // `compare_reporting`, not `compare`: the latter collapses
                // three answers into `None` and only two of them are about the
                // read. `Unplaced::RefusedTooLarge` means the exhaustive
                // fallback was DECLINED because the reference is too large for
                // the traceback budget -- nothing was ruled out -- and
                // printing that as "could not be placed" reports a search that
                // did not happen as a clone that is wrong, in a reply whose
                // whole purpose is to say whether it is. `Unplaced`'s own
                // `Display` keeps the three apart, and is quoted rather than
                // reworded here so this surface cannot drift from the crate
                // that knows which case it hit.
                let r = match pl_sanger::compare_reporting(
                    &rd.seq,
                    &rd.qual,
                    &ref_mol.seq,
                    circular,
                    &p,
                ) {
                    Ok(r) => r,
                    Err(why) => {
                        lines.push(format!(
                            "{}: {why}, so no bases of it were compared",
                            rd.name
                        ));
                        unplaced += 1;
                        continue;
                    }
                };
                // Unknown counts with High: a read with no scores to weigh
                // gives no grounds to dismiss anything.
                undismissible +=
                    r.count(pl_sanger::Confidence::High) + r.count(pl_sanger::Confidence::Unknown);
                lines.push(format!(
                    "{}  {} nt, {} strand, covers {}..{}{}  {:.2}% identity",
                    rd.name,
                    rd.seq.len(),
                    if r.reversed { "reverse" } else { "forward" },
                    r.covered.0,
                    r.covered.1,
                    if r.wrapped { " (crosses origin)" } else { "" },
                    r.identity * 100.0
                ));
                lines.push(match r.reliable {
                    Some((s, e)) => format!("  basecaller stands behind read bases {s}..{e}"),
                    // Which of the two things emptiness means is decided by the
                    // file, not by the emptiness.
                    None if rd.qual.is_empty() && rd.from_file => {
                        format!("  {}", pl_sanger::quality_absence(rd.quality_dropped))
                    }
                    None if rd.qual.is_empty() => {
                        "  no quality values came with these bases, so no difference below can \
                         be dismissed"
                            .into()
                    }
                    None => "  no stretch of this read is reliable".into(),
                });
                for d in r
                    .discrepancies
                    .iter()
                    .filter(|d| show_all || d.confidence != pl_sanger::Confidence::Low)
                {
                    lines.push(format!(
                        "  {:>8}  ref {} -> read {}   {}{}",
                        d.ref_pos,
                        d.ref_base as char,
                        d.read_base as char,
                        match d.quality {
                            Some(q) => format!("Q{q}"),
                            None => "Q?".into(),
                        },
                        pl_sanger::confidence_note(d.confidence, rd.quality_dropped)
                    ));
                }
                // What those bases do to the proteins, which is the question
                // they are a proxy for. Runs are merged first, because a
                // thirty-base deletion is one event; a run is then dropped on
                // the same grounds the base list drops one, so the two cannot
                // disagree about what is worth acting on.
                let changes: Vec<pl_sanger::consequence::Change> =
                    pl_sanger::consequence::merge(&r.discrepancies, ref_mol.seq.len() as u64)
                        .into_iter()
                        .filter(|c| show_all || c.confidence != pl_sanger::Confidence::Low)
                        .collect();
                for v in pl_sanger::consequence::effects(&ref_mol, &changes, fallback) {
                    lines.push(format!("  -> {}: {}", v.cds, v.describe()));
                }
                if r.clean() {
                    lines.push("  no difference worth acting on".into());
                }
                let low = r.count(pl_sanger::Confidence::Low);
                if low > 0 && !show_all {
                    lines.push(format!(
                        "  {low} more below Q{} -- set `all` to list them",
                        p.min_quality
                    ));
                }
            }
            lines.push(String::new());
            if undismissible > 0 {
                lines.push(format!(
                    "{undismissible} difference(s) not dismissible at Q{} across {} read(s)",
                    p.min_quality,
                    reads.len() - unplaced
                ));
            }
            if unplaced > 0 {
                lines.push(format!(
                    "{unplaced} read(s) produced no comparison on this reference -- the reason \
                     is beside each, and `not aligned against all of it` means the search was \
                     declined rather than failed, so nothing about {} was ruled out",
                    if unplaced == 1 { "it" } else { "them" }
                ));
            }
            // A reference with no CDS cannot answer the question the tool is a
            // proxy for, and saying nothing about proteins would read as
            // "the proteins are fine".
            if !ref_mol.features.iter().any(|f| f.kind == "CDS") {
                lines.push(
                    "this reference annotates no CDS, so nothing here is a statement about a \
                     protein"
                        .into(),
                );
            }
            text_result(lines.join("\n"))
        }
        "find_motif" => {
            let path = text_arg(a, "path")?;
            let (m, report) = load(&path)?;
            // A search of nothing is not "no hits". The same distinction
            // `digest` draws: a record declaring 5386 bp and shipping none
            // would otherwise answer with a fact about the plasmid.
            if m.seq.is_empty() {
                return Err(format!("{path}: no bases to search"));
            }
            let pattern = text_arg(a, "motif")?;
            let motif = pl_index::scan::Motif::new(&pattern)
                .map_err(|e| format!("motif {pattern:?}: {e}"))?;
            // THE TOPOLOGY COMES FROM THE FILE. Defaulting to linear here is
            // the bug `pl find-motif` carried: a circular 42 bp record whose
            // only EcoRI site spans bases 40,41,42,1,2,3 printed "no hits" at
            // exit 0, while `pl info`, `pl digest` and `pl primers` on the
            // same bytes all read it as a circle and all found the site. "No
            // hits" has to mean searched-and-absent.
            let circular = match text_arg(a, "topology")?.as_str() {
                "" => m.topology.is_circular(),
                "circular" => true,
                "linear" => false,
                other => return Err(format!("topology {other:?}: expected circular or linear")),
            };
            let row = pl_index::Row {
                state: pl_index::State::Ok,
                topology: if circular {
                    pl_index::Topology::Circular
                } else {
                    pl_index::Topology::Linear
                },
                seq_off: 0,
                seq_bases: m.seq.len() as u64,
                length: m.seq.len() as u64,
                ..Default::default()
            };
            let packed = pl_index::nibble::pack(&m.seq);
            // Capped list, exact count. `find_in_row` returns every hit, and
            // the only thing bounding the reply would then be this list —
            // whereas the count is what makes "is this guide RNA target
            // unique" answerable at all, and reporting 8 for a motif with 400
            // sites would answer it wrongly.
            let (hits, total) = pl_index::scan::find_in_row_capped(&motif, &packed, &row, SHOWN);
            let mut lines = first_record_only(&report);
            lines.push(format!(
                "{}  --  {}, {}",
                motif.describe(),
                extent_of(&m),
                if circular { "circular" } else { "linear" }
            ));
            if total == 0 {
                lines.push("no hits".into());
                return Ok(text_result(lines.join("\n")));
            }
            lines.push(format!("{total} hit(s){}", elided(total as usize, "first")));
            for h in &hits {
                let bases = pl_index::scan::hit_bases(&packed, &row, h, motif.len());
                lines.push(format!(
                    "  {}..{} {} {}{}",
                    h.start,
                    h.end,
                    h.strand.as_str(),
                    String::from_utf8_lossy(&bases),
                    if h.wrapped {
                        "   (wraps the origin)"
                    } else {
                        ""
                    }
                ));
            }
            text_result(lines.join("\n"))
        }
        "primer_sites" => {
            let path = text_arg(a, "path")?;
            let (m, report) = load(&path)?;
            if m.seq.is_empty() {
                return Err(format!("{path}: no bases to anneal a primer to"));
            }
            let wanted = text_arg(a, "primers")?;
            let primers: Vec<&str> = wanted
                .split(',')
                .map(str::trim)
                .filter(|x| !x.is_empty())
                .collect();
            if primers.is_empty() {
                return Err("primers: give at least one primer sequence".into());
            }
            let mut p = pl_primer::Params::default();
            if let Some(n) = whole_arg(a, "seed")? {
                // Bounded by the crate's own constants, not by two literals
                // here. `pl primers` and the GUI's Primers tab already take
                // them from `pl_primer::SEED_MIN`; a third independently
                // written range over one engine parameter is how a surface
                // comes to accept a seed the others refuse.
                p.seed_len = usize::try_from(n)
                    .ok()
                    .filter(|v| (pl_primer::SEED_MIN..=pl_primer::SEED_MAX).contains(v))
                    .ok_or_else(|| {
                        format!(
                            "seed {n}: expected {} to {}",
                            pl_primer::SEED_MIN,
                            pl_primer::SEED_MAX
                        )
                    })?;
            }
            p.seed_mismatch = flag_arg(a, "seed_mismatch")?.unwrap_or(false);
            p.extend_mismatches = !flag_arg(a, "exact")?.unwrap_or(false);
            let circular = m.topology.is_circular();
            let mut lines = first_record_only(&report);
            lines.push(format!(
                "{}, {}",
                extent_of(&m),
                if circular { "circular" } else { "linear" }
            ));
            lines.push(format!(
                "3'-anchored seed of {} bases, {}",
                p.seed_len,
                if p.seed_mismatch {
                    "one mismatch allowed, never at the 3' base"
                } else {
                    "exact"
                }
            ));
            for pr in &primers {
                let bindings = pl_primer::find_bindings(pr.as_bytes(), &m.seq, circular, &p);
                lines.push(format!(
                    "{pr} ({} nt): {} site(s)",
                    pr.len(),
                    bindings.len()
                ));
                for b in bindings.iter().take(SHOWN) {
                    lines.push(format!(
                        "  {} {}..{} footprint {}{}{}{}",
                        b.strand.as_str(),
                        b.start,
                        b.end,
                        b.footprint_str(),
                        if b.has_tail() {
                            format!(", 5' tail {}", b.tail_str())
                        } else {
                            String::new()
                        },
                        match b.tm {
                            Some(t) => format!(", Tm {t:.1} C over the footprint"),
                            // Not a dash, and not an approximate number. A
                            // footprint carrying a mismatch gets no
                            // nearest-neighbour Tm because that model describes
                            // a perfect duplex; its figure would come out too
                            // high, which is wrong in the direction that kills
                            // the reaction.
                            None => ", no Tm: the footprint is not a perfect duplex".into(),
                        },
                        if b.mismatches.is_empty() {
                            String::new()
                        } else {
                            format!(", {} mismatch(es)", b.mismatches.len())
                        },
                    ));
                }
                if bindings.len() > SHOWN {
                    lines.push(format!(
                        "  (first {SHOWN} of {} sites shown)",
                        bindings.len()
                    ));
                }
                // The headline number an assistant needs, stated as a
                // judgement rather than left to be inferred from a row count.
                if bindings.len() > 1 {
                    lines.push(format!(
                        "  {} sites: this primer is not specific to one place",
                        bindings.len()
                    ));
                }
            }
            lines.push(
                "Tm is over the annealed footprint only; a 5' tail never contributes to it".into(),
            );
            text_result(lines.join("\n"))
        }
        "simulate_gel" => {
            let path = text_arg(a, "path")?;
            let (m, report) = load(&path)?;
            if m.seq.is_empty() {
                return Err(format!("{path}: no bases to digest"));
            }
            let wanted = text_arg(a, "enzymes")?;
            let names: Vec<&str> = wanted
                .split(',')
                .map(str::trim)
                .filter(|x| !x.is_empty())
                .collect();
            if names.is_empty() {
                return Err("enzymes: give at least one enzyme name".into());
            }
            // Every name resolved before anything is run, as `digest` does. A
            // name the table does not hold contributes no cuts, and the lane
            // would come back empty — a claim about the plasmid manufactured
            // out of a typo, byte-identical to a true "this does not cut".
            let unknown: Vec<&str> = names
                .iter()
                .copied()
                .filter(|n| pl_enzymes::by_name(n).is_none())
                .collect();
            if !unknown.is_empty() {
                return Err(format!(
                    "no enzyme named {} in the built-in set of {}",
                    unknown.join(", "),
                    pl_enzymes::ENZYMES.len()
                ));
            }
            let mut conditions = pl_gel::Conditions::default();
            if let Some(v) = real_arg(a, "agarose", 0.3, 4.0)? {
                conditions.agarose_percent = v;
            }
            if let Some(v) = real_arg(a, "band_mm", 0.1, 20.0)? {
                conditions.band_mm = v;
            }
            let asked = text_arg(a, "ladder")?;
            let name = if asked.is_empty() { "1kb" } else { &asked };
            let ladder = pl_gel::ladder(name).ok_or_else(|| {
                format!(
                    "no ladder named {name:?}; the ones that ship are {}",
                    pl_gel::LADDERS
                        .iter()
                        .map(|l| l.name)
                        .collect::<Vec<_>>()
                        .join(", ")
                )
            })?;
            // One tube: every enzyme's cuts merge. Running each separately and
            // stacking the results is a different experiment.
            let mut positions = Vec::new();
            for n in &names {
                let Some(e) = pl_enzymes::by_name(n) else {
                    continue;
                };
                positions.extend(pl_enzymes::cut_positions(&m.seq, m.topology, e));
            }
            positions.sort_unstable();
            positions.dedup();
            let lane = names.join("+");
            let mut lines = first_record_only(&report);
            lines.push(format!(
                "{}, {}   {}% agarose, {} ladder, lane {lane}",
                extent_of(&m),
                m.topology.as_str(),
                conditions.agarose_percent,
                ladder.name
            ));
            // An intact circle is NOT one fragment of the contour length. The
            // rule lives in `pl_gel` because `pl gel` once printed `34.1 mm
            // 3180` and drew a band for an enzyme with no site in the plasmid.
            if pl_gel::uncut_circle(positions.len(), m.topology.is_circular()) {
                lines.push(pl_gel::uncut_circle_note(&lane));
                return Ok(text_result(lines.join("\n")));
            }
            let frags = pl_enzymes::fragments_from_cuts(&positions, m.len(), m.topology);
            let sim = pl_gel::Gel::modelled(conditions).run(&frags);
            if positions.is_empty() {
                lines.push("none of these enzymes cuts this molecule".into());
            }
            for g in &sim.groups {
                lines.push(format!(
                    "  {:>6.1} mm  {}{}",
                    g.mm,
                    g.label(),
                    if g.is_merged() {
                        "   one band -- these will not separate"
                    } else {
                        ""
                    }
                ));
            }
            for bp in sim.too_large() {
                lines.push(format!(
                    "      --      {bp}   too large for this gel to place"
                ));
            }
            for bp in sim.too_small() {
                lines.push(format!(
                    "      --      {bp}   too small for this gel to place"
                ));
            }
            let merged: usize = sim.merged().iter().map(|g| g.sizes.len()).sum();
            if merged > 0 {
                lines.push(format!(
                    "{merged} fragment(s) hide in {} band(s): a reader counting bands will not count fragments",
                    sim.merged().len()
                ));
            }
            // The caveat travels with the number. A modelled millimetre that
            // crosses this boundary with nothing saying it is modelled is a
            // figure somebody will size an unknown band against, and there is
            // no terminal beside it to check.
            lines.push(sim.caveat());
            text_result(lines.join("\n"))
        }
        "read_trace" => {
            let path = text_arg(a, "path")?;
            let data = read_bytes(&path)?;
            let t = pl_abif::parse(&data).map_err(|e| format!("{path}: {e}"))?;
            let mut lines = vec![format!(
                "{} base(s), {} ambiguous, {}",
                t.sequence.len(),
                t.ambiguous(),
                // `None` is NO NUMBER, and the file decides which of the two
                // things that means. The sentence is `pl_sanger`'s, so this
                // tool, `pl trace`, `pl sanger`, `verify_clone` and the GUI's
                // Reads panel all say the same thing about the same bytes.
                match t.mean_quality() {
                    Some(q) => format!("mean quality {q:.1}"),
                    None => pl_sanger::quality_absence(t.quality_was_dropped()).to_string(),
                }
            )];
            if !t.sample_name.is_empty() {
                lines.push(format!("sample {}", t.sample_name));
            }
            // A human's correction is a fact the file carries, and it differs
            // from the machine's call in most real traces. Returning one and
            // saying nothing about the other is how a sequence nobody meant to
            // be read gets read.
            match (t.edited(), t.edit_distance()) {
                (true, Some(n)) => lines.push(format!(
                    "a human edited {n} base(s); the sequence below is the machine's call"
                )),
                (true, None) => lines.push(
                    "a human's version differs in length from the machine's; the sequence \
                     below is the machine's call"
                        .into(),
                ),
                _ => {}
            }
            lines.push(String::from_utf8_lossy(&t.sequence).to_string());
            text_result(lines.join("\n"))
        }
        "search_library" => {
            let folder = text_arg(a, "folder")?;
            if folder.is_empty() {
                return Err("folder: give the path to a folder to search".into());
            }
            let root = std::path::Path::new(&folder);
            if !root.is_dir() {
                return Err(format!("{folder}: not a folder"));
            }

            // `motif` or `enzyme`, never both -- the CLI's rule, for the CLI's
            // reason: they disagree about what was asked, and a wrong answer is
            // worse than a missing shorthand. An enzyme name is never allowed to
            // fall through to being read as bases, which would have `enzyme:
            // "BsaI"` search for the literal B-s-a-I.
            let pattern = text_arg(a, "motif")?;
            let enzyme = text_arg(a, "enzyme")?;
            let motif = match (pattern.as_str(), enzyme.as_str()) {
                ("", "") => None,
                (_, "") => Some(
                    pl_index::scan::Motif::new(&pattern)
                        .map_err(|e| format!("motif {pattern:?}: {e}"))?,
                ),
                ("", name) => {
                    let e = pl_enzymes::by_name(name).ok_or_else(|| {
                        format!(
                            "enzyme {name:?}: not in the shipped table; {} enzymes are \
                             available, or give `motif` for the site itself",
                            pl_enzymes::ENZYMES.len()
                        )
                    })?;
                    Some(pl_index::scan::Motif::new(e.site).map_err(|e| e.to_string())?)
                }
                _ => {
                    return Err(format!(
                        "give motif or enzyme, not both: motif {pattern:?} and enzyme \
                         {enzyme:?} are two different questions"
                    ))
                }
            };

            // Counts, so a negative is a refusal rather than a wrap. `as u32`
            // on a value past `u32::MAX` would truncate silently, which is the
            // one outcome worse than refusing.
            let bound = |key: &str| -> Result<Option<u64>, String> {
                match whole_arg(a, key)? {
                    Some(v) if v < 0 => Err(format!("{key} {v}: expected a count, not a negative")),
                    Some(v) => Ok(Some(v as u64)),
                    None => Ok(None),
                }
            };
            let feature_bound = |key: &str| -> Result<Option<u32>, String> {
                match bound(key)? {
                    Some(v) => u32::try_from(v)
                        .map(Some)
                        .map_err(|_| format!("{key} {v}: larger than any feature count can be")),
                    None => Ok(None),
                }
            };

            let filters = pl_index::query::Filters {
                topology: match text_arg(a, "topology")?.as_str() {
                    "" => None,
                    t => Some(pl_index::Topology::from_name(t).ok_or_else(|| {
                        format!("topology {t:?}: expected circular, linear or undeclared")
                    })?),
                },
                state: match text_arg(a, "state")?.as_str() {
                    "" => None,
                    st => Some(pl_index::State::from_name(st).ok_or_else(|| {
                        format!("state {st:?}: expected one of {}", pl_index::State::names())
                    })?),
                },
                min_len: bound("min_length")?,
                max_len: bound("max_length")?,
                min_features: feature_bound("min_features")?,
                max_features: feature_bound("max_features")?,
            };

            let absent = flag_arg(a, "absent")?.unwrap_or(false);
            if absent && motif.is_none() {
                return Err(
                    "absent needs motif or enzyme: it inverts the sequence criterion \
                            and there is nothing here to invert"
                        .into(),
                );
            }

            let name = text_arg(a, "name")?;
            let text = text_arg(a, "text")?;

            // Destructured rather than six chained `.is_some()` calls: a filter
            // added to `Filters` later has to be named here or this stops
            // compiling, where a chain would quietly stop counting it and let a
            // query carrying only that new filter be read as carrying nothing.
            let pl_index::query::Filters {
                topology,
                state,
                min_len,
                max_len,
                min_features,
                max_features,
            } = &filters;
            let filtered = topology.is_some()
                || state.is_some()
                || min_len.is_some()
                || max_len.is_some()
                || min_features.is_some()
                || max_features.is_some();

            // A QUERY WITH NO CRITERIA IS NOT A SEARCH. `pl find <dir>` with
            // none prints every record and says "N record(s) matched", which at
            // a terminal reads as the inventory it is -- a person can see they
            // asked for nothing. Across this boundary it reads as a result: an
            // assistant told to "find the plasmids with the kanamycin marker"
            // that mis-spells the argument would get the entire library back
            // labelled `matched` and report it as the answer. Refused before the
            // walk, so the refusal costs nothing and arrives instead of a
            // folder's worth of rows.
            if motif.is_none() && name.is_empty() && text.is_empty() && !filtered {
                return Err(
                    "search_library needs at least one criterion: motif, enzyme, \
                            name, text, topology, state, a length bound or a feature-count \
                            bound. A query with none matches every record and would come \
                            back as a search result."
                        .into(),
                );
            }

            let depth = match whole_arg(a, "max_depth")? {
                // Refused, not clamped. 0 is IN range and means what it says:
                // measured, a walk bounded at 0 reads the files directly in the
                // folder and reports every subdirectory it did not enter, which
                // is a useful way to ask about one directory. An earlier version
                // refused it on the guess that it would read nothing at all and
                // come back indistinguishable from an empty library; the guess
                // was wrong and the refusal would have removed a real option.
                Some(v) if !(0..=1024).contains(&v) => {
                    return Err(format!("max_depth {v}: expected 0 to 1024"))
                }
                Some(v) => v as usize,
                None => pl_scan::WalkOptions::default().max_depth,
            };
            let limit = match whole_arg(a, "limit")? {
                Some(v) if !(1..=500).contains(&v) => {
                    return Err(format!("limit {v}: expected 1 to 500"))
                }
                Some(v) => v as usize,
                None => 20,
            };

            let (lib, report, used_index) = scan_folder(root, depth);
            let q = pl_index::query::Query {
                name: (!name.is_empty()).then_some(name),
                text: (!text.is_empty()).then_some(text),
                motif: motif.clone(),
                filters,
                absent,
            };
            let results = pl_index::query::run(&lib.rows, &lib.packed, &q);

            let mut lines = Vec::new();
            lines.push(format!(
                "{} record(s) in {} file(s){}",
                report.records,
                report.files_seen,
                if used_index {
                    format!(
                        "; {} row(s) came unchanged from the index `pl index` wrote, {} file(s) \
                         read",
                        report.reused, report.parsed
                    )
                } else {
                    "; no index to read, so every file was read".into()
                }
            ));
            // THE WALK STOPPED EARLY, SO "NO MATCHES" IS NOT AN ANSWER. The
            // CLI puts this on stderr, which nothing on this side of a stdio
            // transport ever shows the caller, so it goes in the reply or it
            // goes nowhere.
            if let Some(why) = &report.incomplete {
                lines.push(format!("scan incomplete: {why}"));
                lines.push(
                    "records under the part that was not walked are missing from everything \
                     below"
                        .into(),
                );
            }
            if !report.unreadable.is_empty() {
                lines.push(format!(
                    "{} file(s) could not be read{}:",
                    report.unreadable.len(),
                    elided(report.unreadable.len(), "first")
                ));
                for (path, why) in report.unreadable.iter().take(SHOWN) {
                    lines.push(format!("  {path}: {why}"));
                }
            }
            lines.push("--".into());

            if let Some(m) = &motif {
                lines.push(format!(
                    "{}{}",
                    m.describe(),
                    if absent {
                        "  --  records WITHOUT it"
                    } else {
                        ""
                    }
                ));
            }
            let matched = results.matches.len();
            if matched == 0 {
                lines.push("no records matched".into());
            } else {
                lines.push(format!(
                    "{matched} record(s) matched{}",
                    if matched > limit {
                        format!(", first {limit} shown")
                    } else {
                        String::new()
                    }
                ));
            }
            for m in results.matches.iter().take(limit) {
                let row = m.row;
                // `hits_total`, never `hits.len()`: the kept coordinates stop
                // at `MAX_RETAINED_HITS` across the whole result set, so on a
                // short motif the list is a prefix and its length is the
                // bound, not the number of sites. That bound is a million, so
                // no test here can reach it -- `pl-index`'s `query` tests
                // build the case and check the count past it. What the test
                // beside this one covers is the four-position display cap.
                let hits = if q.motif.is_none() || absent {
                    String::new()
                } else {
                    let first: Vec<String> = m
                        .hits
                        .iter()
                        .take(4)
                        .map(|h| {
                            format!(
                                "{}{}{}",
                                h.start,
                                h.strand.as_str(),
                                if h.wrapped { "~" } else { "" }
                            )
                        })
                        .collect();
                    format!(
                        "  {} hit(s){}",
                        m.hits_total,
                        if first.is_empty() {
                            String::new()
                        } else {
                            format!(
                                " at {}{}",
                                first.join(", "),
                                if m.hits_total > first.len() as u64 {
                                    ", ..."
                                } else {
                                    ""
                                }
                            )
                        }
                    )
                };
                lines.push(format!(
                    "  {}#{}  {}  {} bp {}{}",
                    row.path,
                    row.record + 1,
                    if row.name.is_empty() {
                        "(unnamed)"
                    } else {
                        &row.name
                    },
                    row.length,
                    row.topology.as_str(),
                    hits
                ));
            }
            if results.dropped_hits > 0 {
                lines.push(format!(
                    "{} hit position(s) were counted but not kept; the positions listed above \
                     are a prefix",
                    results.dropped_hits
                ));
            }

            // GATED ON THE MOTIF, which `Coverage::describe` asks every caller
            // to do and names as the thing a third one would have to repeat.
            // With no sequence criterion `searched` is 0 by design, so an
            // ungated footer reads "0 of 3,047 records searched" under a page of
            // name matches -- the lying footer this whole feature exists to
            // avoid.
            if motif.is_some() {
                lines.push("---".into());
                lines.push(results.coverage.describe());
            }
            text_result(lines.join("\n"))
        }
        "methods" => match pl_doc::topic(&text_arg(a, "topic")?) {
            Some(t) => text_result(pl_doc::methods(t)),
            None => {
                return Err(format!(
                    "unknown topic; try one of {}",
                    pl_doc::TOPICS
                        .iter()
                        .map(|t| t.name)
                        .collect::<Vec<_>>()
                        .join(", ")
                ))
            }
        },
        other => return Err(format!("unknown tool {other:?}")),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn req(text: &str) -> Option<Value> {
        handle(&json::parse(text).expect(text))
    }

    /// A file on disk holding `text`, for the tools that take a path.
    ///
    /// Named per process **and per call**. The per-process half was here first
    /// and closed the race between two test binaries; the per-call half closes
    /// the one inside a single binary, which is the one that actually bit.
    /// `cargo test` runs a suite on several threads, four tests here ask for a
    /// fixture called `orf.fa`, and `fs::write` truncates before it writes — so
    /// one test can open the file in the instant another has emptied it and get
    /// "unrecognised format -- expected SnapGene .dna, GenBank or FASTA".
    ///
    /// Observed **once**, during a `cargo test --workspace` run, as
    /// `a_genetic_code_outside_a_byte_is_refused_rather_than_wrapped` failing
    /// with an error that named neither a genetic code nor a race. Fifteen
    /// consecutive runs of this suite alone did not reproduce it, which bounds
    /// the window as narrow rather than showing it is not there: the four
    /// writes carry identical bytes, so the only losing interleaving is a read
    /// landing between the truncate and the write. The fix rests on that
    /// structural argument and not on a frequency, because one observation
    /// cannot support a frequency. A test that fails at random is worse than a
    /// missing one — it teaches whoever reads the suite to re-run until green.
    fn fixture(name: &str, text: &str) -> String {
        use std::sync::atomic::{AtomicUsize, Ordering};
        static NTH: AtomicUsize = AtomicUsize::new(0);
        let dir = std::env::temp_dir().join(format!("pl-mcp-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("a temp directory");
        let p = dir.join(format!("{}-{name}", NTH.fetch_add(1, Ordering::Relaxed)));
        std::fs::write(&p, text).expect("a fixture");
        p.display().to_string()
    }

    /// Call one tool and return the text it replied with, and whether the reply
    /// was flagged `isError`.
    fn call_tool_full(name: &str, args: Vec<(&str, Value)>) -> (String, bool) {
        let call = json::write(&obj(vec![
            ("jsonrpc", s("2.0")),
            ("id", Value::Number(99.0)),
            ("method", s("tools/call")),
            (
                "params",
                obj(vec![("name", s(name)), ("arguments", obj(args))]),
            ),
        ]));
        let r = req(&call).expect("a reply");
        assert!(r.get("error").is_none(), "not a protocol error: {r:?}");
        let res = r.get("result").unwrap();
        let text = res.get("content").unwrap().as_array().unwrap()[0]
            .get("text")
            .unwrap()
            .as_str()
            .unwrap()
            .to_string();
        let failed = res.get("isError").and_then(Value::as_bool).unwrap_or(false);
        (text, failed)
    }

    /// Call one tool and return the text it replied with, error or not.
    fn call_tool(name: &str, args: Vec<(&str, Value)>) -> String {
        call_tool_full(name, args).0
    }

    // --- plan_mutation ------------------------------------------------------

    /// A GenBank record carrying one CDS, for the mutation tools.
    fn mutable_record(label: &str, extra: &str) -> String {
        // 120 bp of filler, then `M K G F P E C D *`, then 120 more, so a
        // six-base recognition site has room to be unique.
        let flank_a = "AGTAGTCAGAAGTTGCATTAGCCCGACAATCAGTATAGTATTTTATCTGGGTGTCACTGA\
                       ATCAAACAATTGTCCGGGATTTTGGGCTCGAAGCAGAAATGATGGCAGTATTTCTGGGCT";
        let flank_b = "GAACCATAGCTCCATTAAACGGCTCTGGCTCTGTATTGTGCCGACAGGGATTCGGACCGT\
                       AGCGTCTCGTCACAACCTTAGCGCTTCCTCCGTTCGTCCTAGGCAGTTACCAATGTGGTA";
        let seq = format!("{flank_a}ATGAAAGGGTTTCCCGAATGCGATTAA{flank_b}");
        format!(
            "LOCUS       m                        {} bp    DNA     circular SYN 17-DEC-2026
FEATURES             Location/Qualifiers
     CDS             121..147
                     /label=\"{label}\"
{extra}ORIGIN
        1 {seq}
//
",
            seq.len()
        )
    }

    // --- design_primers -----------------------------------------------------

    /// A coordinate past the end of the molecule is a refusal naming both
    /// numbers, not a design that found nothing.
    ///
    /// The two answers lead somewhere opposite. "No pair under these
    /// constraints" is a fact about the template and sends a caller to widen
    /// `flank` or the product window; "that region is not on this molecule" is
    /// a fact about the request, and no amount of loosening will help. An
    /// assistant handed the first for the second reports the construct as
    /// undesignable.
    #[test]
    fn a_region_off_the_end_of_the_template_is_refused_with_both_numbers() {
        let path = fixture("d.gb", &mutable_record("testGene", ""));
        let (text, is_error) = call_tool_full(
            "design_primers",
            vec![("path", s(path)), ("region", s("9000..9100"))],
        );
        assert!(
            is_error,
            "a region off the end came back as a result: {text}"
        );
        assert!(
            text.contains("9000") && text.contains("267"),
            "the refusal names neither the coordinate asked for nor the length \
             available: {text}"
        );
    }

    /// An enzyme name the shipped table does not hold is refused before
    /// anything is designed.
    ///
    /// This is the `digest` arm's documented bug in a second place: there, a
    /// name absent from the table matched nothing and the empty result was
    /// reported as "no cuts" — a claim about the molecule manufactured out of a
    /// gap in the database. Here the failure is worse, because the report is
    /// *positive*: a silently-dropped `add_5` yields a perfectly good pair
    /// described as though it carried the site, and the oligo gets ordered.
    #[test]
    fn an_enzyme_the_table_does_not_hold_is_refused_rather_than_leaving_the_tail_off() {
        let path = fixture("d.gb", &mutable_record("testGene", ""));
        let (text, is_error) = call_tool_full(
            "design_primers",
            vec![
                ("path", s(path)),
                ("region", s("121..147")),
                ("add_5", s("NotAnEnzyme")),
            ],
        );
        assert!(is_error, "an unknown enzyme designed a pair anyway: {text}");
        assert!(
            text.contains("NotAnEnzyme"),
            "the refusal does not name what it refused: {text}"
        );
    }

    /// Turning the off-target scan off is said out loud in the reply.
    ///
    /// It is the one thing this tool does that a designer deferring specificity
    /// to BLAST cannot, so a report that quietly omitted it would be read as a
    /// report that ran it. `pl_design::Report::text` prints `off-target scan:
    /// NOT RUN`; this pins that the flag reaches it rather than being parsed
    /// and dropped.
    #[test]
    fn a_design_that_skipped_the_off_target_scan_says_so() {
        let path = fixture("d.gb", &mutable_record("testGene", ""));
        let (text, is_error) = call_tool_full(
            "design_primers",
            vec![
                ("path", s(path.clone())),
                ("region", s("121..147")),
                ("skip_specificity", Value::Bool(true)),
            ],
        );
        assert!(!is_error, "{text}");
        assert!(
            text.contains("off-target scan: NOT RUN"),
            "the reply does not say the scan was skipped: {text}"
        );
        // And the control: left alone, the same call reports that it ran, so
        // the sentence above is the flag's doing and not a constant.
        let (ran, _) = call_tool_full(
            "design_primers",
            vec![("path", s(path)), ("region", s("121..147"))],
        );
        assert!(
            !ran.contains("NOT RUN"),
            "the scan is reported as skipped even when it was not: {ran}"
        );
    }

    /// `max_pairs` of zero is refused rather than reported as a design with no
    /// pairs in it.
    ///
    /// Zero survives every type check — it is a perfectly good `usize` — and
    /// `pl design` bounds its own `--max` at 1..200 for this reason. Without
    /// the bound the reply is a successful design whose pair list is empty,
    /// which is byte-indistinguishable from a template that cannot be designed
    /// against.
    #[test]
    fn max_pairs_of_zero_is_refused_rather_than_designing_nothing() {
        let path = fixture("d.gb", &mutable_record("testGene", ""));
        let (text, is_error) = call_tool_full(
            "design_primers",
            vec![
                ("path", s(path)),
                ("region", s("121..147")),
                ("max_pairs", Value::Number(0.0)),
            ],
        );
        assert!(is_error, "max_pairs 0 was accepted: {text}");
        assert!(text.contains("max_pairs"), "{text}");
    }

    // --- verify_clone -------------------------------------------------------

    /// Deterministic, unrepetitive bases, for a reference too large for the
    /// exhaustive alignment fallback.
    ///
    /// A `repeat()` of any short motif will not do: every 12-mer in it occurs
    /// once per copy, the seeds cannot agree on a diagonal, and even a read
    /// lifted verbatim out of such a reference reaches the fallback. That made
    /// the first version of the test below assert about a "placed" read that
    /// was never placed. xorshift64 so the bases are fixed for every run and
    /// every platform.
    fn unrepetitive_bases(n: usize) -> String {
        let mut x: u64 = 0x2545_F491_4F6C_DD1D;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                "ACGT".as_bytes()[(x >> 33) as usize % 4] as char
            })
            .collect()
    }

    /// The smallest `.ab1` `pl_abif::parse` accepts: base calls, and qualities
    /// when there are any.
    ///
    /// **Deliberately not a copy of `pl_abif`'s own fixture builder.** That one
    /// is `#[cfg(test)]` inside its crate, so `bins/pl-gui/src/reads.rs` had to
    /// copy it whole -- traces, peak locations, channel order, a Gaussian
    /// generator -- to draw a chromatogram. This surface draws nothing: it
    /// reads `Trace::sequence`, `Trace::quality` and
    /// `Trace::quality_was_dropped()` and nothing else, so a third copy of 90
    /// lines of peak synthesis would be 90 lines nothing here can exercise.
    /// `PBAS2` is the only tag `parse` requires -- `PCON2` is optional by
    /// design, which is the case the `quality` argument covers.
    fn minimal_ab1(calls: &[u8], quality: Option<&[u8]>) -> Vec<u8> {
        ab1(calls, quality, None)
    }

    /// The same, plus a human's `PBAS1` when one is wanted.
    ///
    /// `pl_abif` reads the edited call list from `PBAS1` and the machine's from
    /// `PBAS2`, so a trace that has been corrected needs both tags; `edited`
    /// adds the first. Kept as one builder rather than two so there is one
    /// place that knows the ABIF directory layout.
    fn ab1(calls: &[u8], quality: Option<&[u8]>, edited: Option<&[u8]>) -> Vec<u8> {
        let mut entries: Vec<(&[u8; 4], i32, &[u8])> = vec![(b"PBAS", 2, calls)];
        if let Some(e) = edited {
            entries.push((b"PBAS", 1, e));
        }
        if let Some(q) = quality {
            entries.push((b"PCON", 2, q));
        }
        const HEADER: usize = 128;
        let heap_off = HEADER + entries.len() * 28;
        let (mut dir, mut heap) = (Vec::new(), Vec::new());
        for (name, num, payload) in &entries {
            dir.extend_from_slice(*name);
            dir.extend_from_slice(&num.to_be_bytes());
            dir.extend_from_slice(&2i16.to_be_bytes()); // etype: char
            dir.extend_from_slice(&1i16.to_be_bytes()); // esize
            dir.extend_from_slice(&(payload.len() as i32).to_be_bytes());
            dir.extend_from_slice(&(payload.len() as i32).to_be_bytes());
            if payload.len() <= 4 {
                let mut inline = [0u8; 4];
                inline[..payload.len()].copy_from_slice(payload);
                dir.extend_from_slice(&inline);
            } else {
                dir.extend_from_slice(&((heap_off + heap.len()) as i32).to_be_bytes());
                heap.extend_from_slice(payload);
            }
            dir.extend_from_slice(&0i32.to_be_bytes()); // data handle
        }
        let mut out = vec![0u8; HEADER];
        out[..4].copy_from_slice(b"ABIF");
        out[4..6].copy_from_slice(&101u16.to_be_bytes());
        out[6..10].copy_from_slice(b"tdir");
        out[10..14].copy_from_slice(&1i32.to_be_bytes());
        out[14..16].copy_from_slice(&1023i16.to_be_bytes());
        out[16..18].copy_from_slice(&28i16.to_be_bytes());
        out[18..22].copy_from_slice(&(entries.len() as i32).to_be_bytes());
        out[22..26].copy_from_slice(&((entries.len() * 28) as i32).to_be_bytes());
        out[26..30].copy_from_slice(&(HEADER as i32).to_be_bytes());
        out.extend_from_slice(&dir);
        out.extend_from_slice(&heap);
        out
    }

    /// Write bytes to a fixture path, for the formats `fixture` cannot take as
    /// a `&str`.
    fn binary_fixture(name: &str, bytes: &[u8]) -> String {
        let path = fixture(name, "");
        std::fs::write(&path, bytes).expect("a fixture");
        path
    }

    /// The `.ab1` path works, and a chromatogram's Phred scores reach the
    /// verdict.
    ///
    /// `read_sequence` is the convenient input and `reads` is the real one: a
    /// user has chromatograms, not strings. Everything that distinguishes the
    /// two -- the qualities, and therefore whether a difference can be
    /// dismissed at all -- only exists on this branch, so a suite that covered
    /// only `read_sequence` would have tested `verify_clone` without ever
    /// reading a quality value.
    ///
    /// The two reads differ from the reference at the same base and differ only
    /// in what the basecaller thought of it: at Q40 the difference is worth
    /// acting on, at Q2 it is as likely to be the read as the clone. One tool,
    /// two verdicts, from the scores alone.
    #[test]
    fn a_chromatograms_quality_scores_decide_whether_a_difference_counts() {
        let reference = fixture("v.gb", &mutable_record("testGene", ""));
        // The CDS with its fourth codon's first base changed: TTT -> GTT.
        let calls = b"ATGAAAGGGGTTCCCGAATGCGATTAA";

        let confident = binary_fixture("good.ab1", &minimal_ab1(calls, Some(&[40u8; 27])));
        let (text, is_error) = call_tool_full(
            "verify_clone",
            vec![("reference", s(reference.clone())), ("reads", s(confident))],
        );
        assert!(!is_error, "{text}");
        assert!(
            text.contains("Q40"),
            "the chromatogram's quality scores never reached the reply: {text}"
        );
        assert!(
            text.contains("difference(s) not dismissible"),
            "a Q40 difference was dismissed: {text}"
        );
        assert!(
            text.contains("testGene"),
            "the protein consequence is missing from the .ab1 path: {text}"
        );

        let doubtful = binary_fixture("poor.ab1", &minimal_ab1(calls, Some(&[2u8; 27])));
        let (text, is_error) = call_tool_full(
            "verify_clone",
            vec![("reference", s(reference)), ("reads", s(doubtful))],
        );
        assert!(!is_error, "{text}");
        assert!(
            text.contains("no difference worth acting on"),
            "a Q2 difference was treated as real: {text}"
        );
        assert!(
            text.contains("more below Q20"),
            "the reply hides the difference instead of counting it: {text}"
        );
    }

    /// An `.ab1` whose quality values could not be read says so, rather than
    /// saying the file never had any.
    ///
    /// `pl_abif` separates the two on purpose and `pl_sanger::quality_absence`
    /// holds the two sentences. This pins that `verify_clone` carries the flag
    /// through from the trace instead of deciding from emptiness -- the defect
    /// both CLI read verbs had, where a damaged chromatogram printed output
    /// byte-identical to a control that genuinely carries no scores.
    #[test]
    fn a_chromatogram_whose_scores_could_not_be_read_is_not_called_unscored() {
        let reference = fixture("v.gb", &mutable_record("testGene", ""));
        let calls = b"ATGAAAGGGTTTCCCGAATGCGATTAA";

        // No `PCON2` at all: the facility sent no scores.
        let none = binary_fixture("none.ab1", &minimal_ab1(calls, None));
        let (text, _) = call_tool_full(
            "verify_clone",
            vec![("reference", s(reference.clone())), ("reads", s(none))],
        );
        assert!(
            text.contains("no quality values in this file"),
            "a file that genuinely has no scores is described some other way: {text}"
        );

        // `PCON2` in the directory with its payload past the end of the file:
        // the scores exist and were lost. Truncating after the header's own
        // declared directory leaves the record readable and its data not.
        let mut damaged = minimal_ab1(calls, Some(&[30u8; 27]));
        damaged.truncate(128 + 2 * 28 + 27);
        let dropped = binary_fixture("damaged.ab1", &damaged);
        let (text, is_error) = call_tool_full(
            "verify_clone",
            vec![("reference", s(reference)), ("reads", s(dropped))],
        );
        assert!(!is_error, "{text}");
        assert!(
            !text.contains("no quality values in this file"),
            "a damaged file is reported as one that never had scores: {text}"
        );
        assert!(
            text.contains("could not be read"),
            "the reply does not say the scores were lost rather than absent: {text}"
        );
    }

    /// A search the aligner DECLINED is not reported as a clone that is wrong.
    ///
    /// [`pl_sanger::compare`] collapses three outcomes into `None` and only two
    /// of them are about the read. `Unplaced::RefusedTooLarge` means the
    /// seeds disagreed and the reference is too large for the exhaustive
    /// fallback inside the traceback budget: **nothing was ruled out, the
    /// search was declined.** This tool answers "did my clone work?", so
    /// spelling that like `NotFound` tells a user their construct is wrong on
    /// the strength of a comparison that never ran. `bins/pl-gui/src/reads.rs`
    /// carries the same rule in as many words -- "'we did not look' and 'we
    /// looked and found nothing' are different answers and only one of them is
    /// about the read".
    ///
    /// The fixture is sized from the budget rather than guessed: 512 MiB at
    /// three bytes a cell buys a 1 kb read against about 175 kb of reference,
    /// so 1 kb against 400 kb is over it by a factor that no rounding in
    /// `traceback_bytes` can rescue.
    ///
    /// PROVEN TO FAIL: with `pl_sanger::compare` in place of
    /// `compare_reporting`, as first written, this reported
    ///
    /// ```text
    /// <read_sequence 1000nt>: could not be placed on this reference, so no bases were compared for it
    /// ```
    ///
    /// and the assertion fired with `a declined search is reported as a read
    /// that does not match`.
    #[test]
    fn a_declined_search_is_not_reported_as_a_clone_that_does_not_match() {
        // A reference far past what the fallback will allocate for, and a read
        // that shares no 12-mer with it so the seeds cannot agree either.
        let reference = unrepetitive_bases(400_000);
        let path = fixture("v-big.fa", &format!(">big\n{reference}\n"));
        let read = "CCCGGG".repeat(167);
        let (text, is_error) = call_tool_full(
            "verify_clone",
            vec![("reference", s(path)), ("read_sequence", s(read))],
        );
        assert!(!is_error, "{text}");
        assert!(
            !text.contains("could not be placed"),
            "a declined search is reported as a read that does not match: {text}"
        );
        assert!(
            text.contains("not aligned against all of it"),
            "the reply does not say the search was declined rather than failed: {text}"
        );
        // And either way it contributes no differences, because no bases of it
        // were compared.
        assert!(
            !text.contains("difference(s) not dismissible"),
            "a read nothing was compared for was counted as a difference: {text}"
        );
    }

    /// A read that genuinely does not match contributes no differences.
    ///
    /// `pl sanger` shared one accumulator between the unplaced reads and the
    /// discrepancies, and printed "no difference worth acting on" for a clean
    /// read followed by "1 difference(s) not dismissible at Q20 across 2
    /// read(s)" -- which reads as a mutation in the clone, in a reply whose
    /// whole purpose is to answer whether there is one. Zero bases were ever
    /// compared for the read that produced that count.
    #[test]
    fn a_read_that_places_nothing_is_not_counted_among_the_differences() {
        let reference = unrepetitive_bases(400_000);
        let path = fixture("v-big.fa", &format!(">big\n{reference}\n"));
        // One read lifted straight out of the reference -- unique by
        // construction, so its seeds agree and it is placed without the
        // fallback -- and one the aligner will not place at all.
        let exact = reference[1_000..1_900].to_string();
        let foreign = "CCCGGG".repeat(167);
        let (text, is_error) = call_tool_full(
            "verify_clone",
            vec![
                ("reference", s(path)),
                ("read_sequence", s(format!("{exact},{foreign}"))),
            ],
        );
        assert!(!is_error, "{text}");
        assert!(
            text.contains("no bases of it were compared"),
            "the read that placed nothing is not reported as placing nothing: {text}"
        );
        assert!(
            !text.contains("difference(s) not dismissible"),
            "a read where no bases were compared was counted as a difference: {text}"
        );
        assert!(
            text.contains("1 read(s) produced no comparison"),
            "the reply does not account for the read it skipped: {text}"
        );
    }

    /// A difference with no quality value behind it is not dismissed, and the
    /// read carrying it is not called clean.
    ///
    /// The asymmetry is the point: [`pl_sanger::Report::clean`] treats
    /// `Unknown` as counting against being clean, because a file with no scores
    /// gives no grounds to dismiss anything. Printing "no difference worth
    /// acting on" directly above a difference is the failure this prevents.
    ///
    /// PROVEN TO FAIL: with the difference list filtered to
    /// `d.confidence == Confidence::High`, which drops the unscored difference
    /// from the reply, this reports
    ///
    /// ```text
    /// the difference is not listed at all: reference /tmp/.../v.gb, 267 bp circular
    /// ```
    ///
    /// An earlier version asserted only `text.contains("no quality")` and
    /// stayed GREEN under that same break, because the per-read header one line
    /// above says "no quality values came with these bases" -- the assertion
    /// was satisfied by a sentence about the file and not by the row it was
    /// written to check. The lookup below is anchored on the row itself.
    #[test]
    fn a_difference_with_no_quality_behind_it_is_not_dismissed() {
        let path = fixture("v.gb", &mutable_record("testGene", ""));
        // The CDS with its fourth codon's first base changed: TTT -> GTT.
        let read = "ATGAAAGGGGTTCCCGAATGCGATTAA";
        let (text, is_error) = call_tool_full(
            "verify_clone",
            vec![("reference", s(path)), ("read_sequence", s(read))],
        );
        assert!(!is_error, "{text}");
        assert!(
            !text.contains("no difference worth acting on"),
            "a read with an unscored difference was called clean: {text}"
        );
        let row = text
            .lines()
            .find(|l| l.contains("ref T -> read G"))
            .unwrap_or_else(|| panic!("the difference is not listed at all: {text}"));
        assert!(
            row.contains("Q?") && row.trim_end().ends_with("no quality"),
            "the difference row does not say it carries no score: {row:?}"
        );
        assert!(
            text.contains("difference(s) not dismissible"),
            "an unscored difference was dropped from the count: {text}"
        );
    }

    /// A difference inside an annotated gene is reported as what it does to the
    /// protein, named.
    ///
    /// Bases are a proxy for the question actually being asked. `1432 C>T`
    /// needs the CDS to become an answer, which is why this tool keeps the
    /// reference *molecule* and not just its bases.
    #[test]
    fn a_difference_inside_a_gene_is_named_as_a_protein_change() {
        let path = fixture("v.gb", &mutable_record("testGene", ""));
        let read = "ATGAAAGGGGTTCCCGAATGCGATTAA";
        let (text, is_error) = call_tool_full(
            "verify_clone",
            vec![("reference", s(path)), ("read_sequence", s(read))],
        );
        assert!(!is_error, "{text}");
        assert!(
            text.contains("testGene"),
            "the gene the change falls in is not named: {text}"
        );
    }

    /// A reference with no CDS says so, rather than saying nothing about
    /// proteins and letting silence read as reassurance.
    ///
    /// Every other read in this tool's reply that has a protein consequence
    /// prints one. A reference that *cannot* have one therefore produces output
    /// shaped exactly like a clone whose proteins are all intact.
    #[test]
    fn a_reference_with_no_cds_says_so_rather_than_implying_the_protein_survived() {
        let path = fixture("v.fa", &format!(">bare\n{SIXTY}\n"));
        let (text, is_error) = call_tool_full(
            "verify_clone",
            vec![("reference", s(path)), ("read_sequence", s(SIXTY))],
        );
        assert!(!is_error, "{text}");
        assert!(
            text.contains("annotates no CDS"),
            "a reference with no gene in it says nothing about genes: {text}"
        );
    }

    /// A multi-record reference carries the record note, and carries it *above*
    /// the verdict.
    ///
    /// [`first_record_only`] exists because `load` returns record 1 and every
    /// tool then answers about it as though it were the file. This is the sharp
    /// case for that: "the clone is right" is a claim whose scope has to travel
    /// with it, and a reader who takes it as a claim about the file they named
    /// has been told their construct is correct against a reference they did
    /// not choose.
    #[test]
    fn a_multi_record_reference_says_so_before_it_says_anything_about_the_clone() {
        let a = format!("ATGAAAGGGTTTCCCGAATGCGATTAA{}", "A".repeat(40));
        let path = fixture(
            "v-multi.fa",
            &format!(">recA\n{a}\n>recB\n{}\n", "ACGT".repeat(20)),
        );
        let (text, is_error) = call_tool_full(
            "verify_clone",
            vec![
                ("reference", s(path)),
                ("read_sequence", s("ATGAAAGGGTTTCCCGAATGCGATTAA")),
            ],
        );
        assert!(!is_error, "{text}");
        let note = text
            .find("this file holds 2 records")
            .unwrap_or_else(|| panic!("no record note at all: {text}"));
        let verdict = text
            .find("reference ")
            .unwrap_or_else(|| panic!("no reference line at all: {text}"));
        assert!(
            note < verdict,
            "the record note comes after the verdict it qualifies: {text}"
        );
    }

    #[test]
    fn plan_mutation_names_the_codon_and_the_base_it_changes() {
        let path = fixture("m.gb", &mutable_record("testGene", ""));
        let text = call_tool(
            "plan_mutation",
            vec![
                ("file", s(path)),
                ("residue", Value::Number(2.0)),
                ("to", s("E")),
                ("table", Value::Number(1.0)),
            ],
        );
        assert!(
            text.contains("residue 2 of 9, K -> E"),
            "the request, with the protein's length: {text}"
        );
        assert!(text.contains("AAA -> GAA at 124A>G"), "{text}");
        assert!(text.contains("missense"), "{text}");
        assert!(
            text.contains("measured over 9 codon(s)"),
            "the preference's denominator must be stated: {text}"
        );
        assert!(
            text.contains("Nothing was written"),
            "and that it writes nothing: {text}"
        );
    }

    #[test]
    fn plan_mutation_without_a_target_recodes_in_place() {
        // `to` omitted is a silent recoding, not an error and not a default
        // residue.
        let path = fixture("m.gb", &mutable_record("testGene", ""));
        let text = call_tool(
            "plan_mutation",
            vec![
                ("file", s(path)),
                ("residue", Value::Number(5.0)),
                ("table", Value::Number(1.0)),
            ],
        );
        assert!(
            text.contains("recode residue 5 of 9 (P) without changing the protein"),
            "{text}"
        );
        assert!(text.contains("synonymous"), "{text}");
        assert!(!text.contains("missense"), "{text}");
    }

    #[test]
    fn plan_mutation_will_not_choose_between_two_genes() {
        // `residue 2` means a different thing in each, so a default would make
        // the answer depend on which gene the asker had in mind.
        let two = mutable_record(
            "alpha",
            "     CDS             121..147\n                     /label=\"beta\"\n",
        );
        let path = fixture("two.gb", &two);
        let (text, is_err) = call_tool_full(
            "plan_mutation",
            vec![
                ("file", s(path.clone())),
                ("residue", Value::Number(2.0)),
                ("to", s("E")),
            ],
        );
        assert!(is_err, "{text}");
        assert!(
            text.contains("alpha") && text.contains("beta"),
            "the refusal must name the choices: {text}"
        );

        let text = call_tool(
            "plan_mutation",
            vec![
                ("file", s(path)),
                ("cds", s("beta")),
                ("residue", Value::Number(2.0)),
                ("to", s("E")),
            ],
        );
        assert!(text.contains("beta"), "{text}");
    }

    #[test]
    fn plan_mutation_refuses_a_residue_the_protein_does_not_reach() {
        let path = fixture("m.gb", &mutable_record("testGene", ""));
        let (text, is_err) = call_tool_full(
            "plan_mutation",
            vec![
                ("file", s(path)),
                ("residue", Value::Number(400.0)),
                ("to", s("A")),
            ],
        );
        assert!(is_err, "{text}");
        assert!(
            text.contains("400") && text.contains("9 residues long"),
            "the refusal must say how long the protein is: {text}"
        );
    }

    #[test]
    fn plan_mutation_refuses_half_a_residue() {
        // A residue index is a count, and 2.5 of a protein is not a position.
        let path = fixture("m.gb", &mutable_record("testGene", ""));
        let (text, is_err) = call_tool_full(
            "plan_mutation",
            vec![
                ("file", s(path)),
                ("residue", Value::Number(2.5)),
                ("to", s("A")),
            ],
        );
        assert!(is_err, "{text}");
        assert!(text.contains("whole number"), "{text}");
    }

    #[test]
    fn initialize_answers_with_the_protocol_version_and_a_name() {
        let r = req(r#"{"jsonrpc":"2.0","id":1,"method":"initialize"}"#).expect("a reply");
        assert_eq!(
            r.get("result")
                .unwrap()
                .get("protocolVersion")
                .unwrap()
                .as_str(),
            Some(PROTOCOL)
        );
        assert_eq!(r.get("id").unwrap().as_i64(), Some(1));
        assert_eq!(r.get("jsonrpc").unwrap().as_str(), Some("2.0"));
    }

    #[test]
    fn a_notification_gets_no_reply() {
        // Answering one is a protocol violation, and some clients treat an
        // unexpected response as a broken server.
        assert!(req(r#"{"jsonrpc":"2.0","method":"notifications/initialized"}"#).is_none());
        assert!(req(r#"{"jsonrpc":"2.0","method":"tools/list"}"#).is_none());
        // The same call *with* an id does get one.
        assert!(req(r#"{"jsonrpc":"2.0","id":2,"method":"tools/list"}"#).is_some());
    }

    /// The `methods` tool's schema must enumerate every topic `pl-doc` has, and
    /// the `annotate` tool must not describe the shipped database as unreviewed.
    ///
    /// PROVEN TO FAIL at 713bd3b, on both arms:
    ///
    /// * the topic parameter advertised "tm, digest, gel, orfs, sanger,
    ///   annotate, checksum, goldengate or primers" — 9 of `TOPICS`' 11, with
    ///   `cloning` and `design` missing. This is the one surface where the
    ///   enumeration *is* the machine-readable contract, and the failure is
    ///   silent rather than loud: an assistant asked for the methods paragraph
    ///   for a primer *design*, finding no `design`, calls
    ///   `methods(topic="primers")` and gets the primer *binding site*
    ///   paragraph — a well-formed methods paragraph about a different
    ///   operation. The GUI already builds its list from `TOPICS` itself, with
    ///   a comment saying a second hand-written list "would go out of date
    ///   against the first the next time a topic is added". It did.
    /// * `annotate` said "The shipped database is entirely unreviewed, so this
    ///   returns nothing unless include_proposed is set". Measured against the
    ///   compiled-in tables: 89 of 89 rows are signed, so the default call
    ///   returns 89 records' worth of hits and the sentence told the assistant
    ///   the opposite of what the tool does.
    ///
    /// Both arms read the description out of the live schema rather than out of
    /// a copy here, so the check tracks the contract a client actually sees.
    #[test]
    fn the_schema_descriptions_match_what_the_tools_do() {
        let r = req(r#"{"jsonrpc":"2.0","id":1,"method":"tools/list"}"#).unwrap();
        let tools = r
            .get("result")
            .unwrap()
            .get("tools")
            .unwrap()
            .as_array()
            .unwrap();
        let described = |tool: &str, prop: &str| -> String {
            let t = tools
                .iter()
                .find(|t| t.get("name").unwrap().as_str() == Some(tool))
                .unwrap_or_else(|| panic!("no {tool} tool"));
            let v = if prop.is_empty() {
                t.get("description").unwrap()
            } else {
                t.get("inputSchema")
                    .unwrap()
                    .get("properties")
                    .unwrap()
                    .get(prop)
                    .unwrap_or_else(|| panic!("{tool} declares no {prop}"))
                    .get("description")
                    .unwrap()
            };
            v.as_str().unwrap().to_string()
        };

        let topics = described("methods", "topic");
        for t in pl_doc::TOPICS {
            assert!(
                topics.contains(t.name),
                "the methods schema does not offer {:?}, so a client asking for \
                 it has to guess: {topics:?}",
                t.name
            );
        }

        let annotate = described("annotate", "");
        let (db, _) = pl_features::Db::builtin();
        let signed = db.reviewed().records.len();
        assert!(
            signed > 0,
            "if the shipped database really is unsigned again, this test and \
             the annotate description both describe the new state"
        );
        assert!(
            !annotate.contains("entirely unreviewed"),
            "the annotate schema calls the database entirely unreviewed while \
             {signed} of {} rows are signed: {annotate:?}",
            db.records.len()
        );
    }

    /// Does `text` make `claim` in its own voice, rather than quoting it?
    ///
    /// An occurrence whose nearest preceding non-space character opens a
    /// quotation — `"`, `“` or a backtick — is somebody being quoted, and a
    /// correction that says what a sentence *used* to say has to be able to
    /// print the old sentence. The same six lines are in
    /// `crates/pl-scan/src/lib.rs` and `crates/pl-doc/src/lib.rs`, which guard
    /// the same class of stale claim in their own files; sharing them would
    /// mean a new workspace member existing only to hold one predicate.
    fn asserts(text: &str, claim: &str) -> bool {
        text.match_indices(claim).any(|(i, _)| {
            !matches!(
                text[..i].chars().rev().find(|c| !c.is_whitespace()),
                Some('"') | Some('\u{201c}') | Some('`')
            )
        })
    }

    /// The module header describes the database that ships, not the one that
    /// shipped the morning it was written.
    ///
    /// PROVEN TO FAIL at c44757b:
    ///
    /// ```text
    /// the module header says "currently none" while 89 of 89 rows are signed
    /// ```
    ///
    /// [`the_schema_descriptions_match_what_the_tools_do`] above reads the live
    /// tool schema, which is why the same sentence was found and corrected
    /// there — it is the second arm of that test's own PROVEN TO FAIL record,
    /// against `713bd3b` — and left standing 940 lines higher, in this file's
    /// front matter, where nothing looked. A `//!` block never crosses the
    /// wire, so no assistant was misled
    /// by it — the reader it misleads is whoever opens this file to check the
    /// project's central trust claim, which is what a front matter is for.
    ///
    /// Whitespace-normalised before searching, because the claim wrapped across
    /// two comment lines — "reviewed — currently" / "none — rather than" — and
    /// a line-by-line `contains` would never have seen it.
    #[test]
    fn the_module_header_describes_the_database_that_ships() {
        const SELF: &str = include_str!("main.rs");
        let (db, errors) = pl_features::Db::builtin();
        assert!(errors.is_empty(), "{errors:?}");
        let signed = db.reviewed().records.len();
        assert!(
            signed > 0,
            "the premise: if the shipped tables really are unsigned again, this \
             test and the header it constrains both describe the new state"
        );

        let header: String = SELF
            .lines()
            .take_while(|l| l.starts_with("//!") || l.trim().is_empty())
            // The `//!` goes before the join, not after: leaving it in puts a
            // marker between every pair of words that wrapped, and this claim
            // wrapped. A first draft of this test kept the prefixes, found
            // "currently //! none" where it was looking for "currently none",
            // and passed against the very sentence it was written for.
            .map(|l| l.trim_start_matches("//!"))
            .collect::<Vec<_>>()
            .join(" ");
        let header: String = header.split_whitespace().collect::<Vec<_>>().join(" ");
        assert!(
            header.contains("read-only"),
            "the header no longer starts where this test thinks it does: \
             {header}"
        );
        for claim in [
            "currently none",
            "nothing reviewed",
            "none reviewed",
            "0 reviewed",
            "no reviewed records",
            "entirely unreviewed",
        ] {
            assert!(
                !asserts(&header, claim),
                "the module header says {claim:?} while {signed} of {} records \
                 carry a curator sign-off",
                db.records.len()
            );
        }
    }

    #[test]
    fn every_tool_declares_a_schema_a_client_can_use() {
        let r = req(r#"{"jsonrpc":"2.0","id":1,"method":"tools/list"}"#).unwrap();
        let tools = r
            .get("result")
            .unwrap()
            .get("tools")
            .unwrap()
            .as_array()
            .unwrap();
        assert!(tools.len() >= 7);
        for t in tools {
            let name = t.get("name").unwrap().as_str().unwrap();
            assert!(!name.is_empty());
            assert!(
                t.get("description").unwrap().as_str().unwrap().len() > 20,
                "{name} has no useful description"
            );
            let schema = t.get("inputSchema").unwrap();
            assert_eq!(schema.get("type").unwrap().as_str(), Some("object"));
            let required = schema.get("required").unwrap().as_array().unwrap();
            let props = schema.get("properties").unwrap();
            for r in required {
                let k = r.as_str().unwrap();
                assert!(
                    props.get(k).is_some(),
                    "{name} requires {k} and does not declare it"
                );
            }
        }
    }

    /// `docs/MCP.md` is the page a reader configures a client from, and the
    /// table in it is a list of tool names. A list of names kept by hand beside
    /// a list of names kept by the code is the oldest way for documentation to
    /// start lying: add a tool and the page silently describes the server one
    /// release ago, which is worse than no page, because a reader who finds
    /// nine tools where the page promised ten blames their own configuration.
    ///
    /// THE CONTRACT IS THE ROW SHAPE: in that file, and only in the tool table,
    /// a line begins with "| `". Every other table there starts its rows with a
    /// word. If a future row breaks that, this test fails loudly rather than
    /// quietly checking nothing — which is the failure mode it exists to
    /// prevent in the first place.
    ///
    /// PROVEN TO FAIL, four ways, with the message each one produced:
    /// deleting the `methods` row gives `docs/MCP.md does not document:
    /// methods`; renaming the `digest` row to `digests` gives `docs/MCP.md does
    /// not document: digest` -- the MISSING check fires first, so the renamed
    /// row is reported as the absence it is and not as an invention; adding a
    /// row for a tool nobody wrote gives `docs/MCP.md documents tools that do
    /// not exist: simulate_gel`; and prefixing every row so none starts with
    /// "| `" gives `no tool table found in docs/MCP.md`.
    #[test]
    fn the_mcp_page_documents_exactly_the_tools_that_exist() {
        const PAGE: &str = include_str!("../../../docs/MCP.md");

        let documented: Vec<&str> = PAGE
            .lines()
            .filter_map(|l| l.strip_prefix("| `"))
            .filter_map(|r| r.split('`').next())
            .collect();
        assert!(
            documented.len() > 5,
            "no tool table found in docs/MCP.md -- its rows no longer start \
             with \"| `\", so this test was checking nothing"
        );

        let r = req(r#"{"jsonrpc":"2.0","id":1,"method":"tools/list"}"#).unwrap();
        let tools = r
            .get("result")
            .unwrap()
            .get("tools")
            .unwrap()
            .as_array()
            .unwrap();
        let real: Vec<&str> = tools
            .iter()
            .map(|t| t.get("name").unwrap().as_str().unwrap())
            .collect();

        let missing: Vec<&&str> = real.iter().filter(|n| !documented.contains(n)).collect();
        assert!(
            missing.is_empty(),
            "docs/MCP.md does not document: {}",
            missing.iter().map(|n| **n).collect::<Vec<_>>().join(", ")
        );
        let invented: Vec<&&str> = documented.iter().filter(|n| !real.contains(n)).collect();
        assert!(
            invented.is_empty(),
            "docs/MCP.md documents tools that do not exist: {}",
            invented.iter().map(|n| **n).collect::<Vec<_>>().join(", ")
        );

        // The page spells the count out twice in prose, where no table keeps it
        // honest.
        const WORDS: &[&str] = &[
            "zero",
            "one",
            "two",
            "three",
            "four",
            "five",
            "six",
            "seven",
            "eight",
            "nine",
            "ten",
            "eleven",
            "twelve",
            "thirteen",
            "fourteen",
            "fifteen",
            "sixteen",
            "seventeen",
            "eighteen",
            "nineteen",
            "twenty",
        ];
        let word = WORDS
            .get(real.len())
            .unwrap_or_else(|| panic!("{} tools and no word for it", real.len()));
        for phrase in [
            format!("{word} read-only tools"),
            format!("lists {word} tools"),
        ] {
            assert!(
                PAGE.contains(&phrase),
                "there are {} tools, so docs/MCP.md should say \"{phrase}\"",
                real.len()
            );
        }

        // The revision the server declares, quoted on the page a reader pastes
        // its client configuration from.
        assert!(
            PAGE.contains(PROTOCOL),
            "docs/MCP.md does not quote the protocol revision {PROTOCOL} that \
             this server declares"
        );
    }

    #[test]
    fn no_tool_can_write_anything() {
        // Every tool here reads. An assistant driving a tool server is exactly
        // where an accidental overwrite is unrecoverable, and there is no undo
        // across a process boundary.
        let r = req(r#"{"jsonrpc":"2.0","id":1,"method":"tools/list"}"#).unwrap();
        let tools = r
            .get("result")
            .unwrap()
            .get("tools")
            .unwrap()
            .as_array()
            .unwrap();
        for t in tools {
            let name = t.get("name").unwrap().as_str().unwrap();
            for forbidden in ["write", "save", "convert", "edit", "delete", "export"] {
                assert!(
                    !name.contains(forbidden),
                    "{name} sounds like it mutates something"
                );
            }
        }
    }

    #[test]
    fn a_bad_argument_is_a_tool_error_and_not_a_protocol_error() {
        // A JSON-RPC error means the *call* was malformed and clients often
        // surface it as a broken server. "No such file" is a well-formed call
        // with a bad argument, and the model should see it and correct itself.
        let r = req(r#"{"jsonrpc":"2.0","id":3,"method":"tools/call",
                "params":{"name":"read_molecule","arguments":{"path":"nope.gb"}}}"#)
        .unwrap();
        assert!(r.get("error").is_none(), "not a protocol error: {r:?}");
        let res = r.get("result").unwrap();
        assert_eq!(res.get("isError").unwrap().as_bool(), Some(true));
        let text = res.get("content").unwrap().as_array().unwrap()[0]
            .get("text")
            .unwrap()
            .as_str()
            .unwrap();
        assert!(text.contains("nope.gb"), "{text}");
    }

    #[test]
    fn an_unknown_method_is_a_protocol_error() {
        let r = req(r#"{"jsonrpc":"2.0","id":4,"method":"nope"}"#).unwrap();
        assert_eq!(
            r.get("error").unwrap().get("code").unwrap().as_i64(),
            Some(-32601)
        );
    }

    #[test]
    fn annotate_carries_its_caveat_across_the_process_boundary() {
        // The whole point. An assistant repeats what it is handed, so "nothing
        // found" without the reason would be read as "this plasmid has no known
        // features" — which is a claim the database cannot support.
        // Paths in a test are relative to the crate, not the workspace.
        let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/library-fixture/a.gb");
        assert!(fixture.exists(), "{}", fixture.display());
        let call = json::write(&obj(vec![
            ("jsonrpc", s("2.0")),
            ("id", Value::Number(5.0)),
            ("method", s("tools/call")),
            (
                "params",
                obj(vec![
                    ("name", s("annotate")),
                    (
                        "arguments",
                        obj(vec![("path", s(fixture.display().to_string()))]),
                    ),
                ]),
            ),
        ]));
        let r = req(&call).unwrap();
        let text = r
            .get("result")
            .unwrap()
            .get("content")
            .unwrap()
            .as_array()
            .unwrap()[0]
            .get("text")
            .unwrap()
            .as_str()
            .unwrap();
        // Until 2026-07-28 this asserted the *other* caveat — "Nothing was
        // searched: 0 of N reviewed" — because the shipped table was entirely
        // unsigned. Signing it off silenced that branch and left this fixture
        // returning a bare "nothing found", which is exactly the sentence the
        // test exists to prevent an assistant from relaying. The caveat moved
        // rather than disappeared, so the assertion moves with it.
        assert!(text.contains("nothing found"), "{text}");
        assert!(
            text.contains("not that the molecule has no known features"),
            "an empty result crossed the boundary without its bound: {text}"
        );
        assert!(text.contains("curated record(s) searched"), "{text}");
    }

    /// `PLF:0001` — AmpR, 861 bases — as the shipped database actually holds
    /// it, plus the name the reply will print for it.
    ///
    /// Read out of [`pl_features::Db::builtin`] rather than pasted in, because
    /// the tool searches `Db::builtin().reviewed()` and a pasted copy would
    /// silently stop being the thing under test the first time the row is
    /// re-derived. Panics loudly if the row is gone or unsigned: that is a fact
    /// about the shipped database worth failing over, not a reason to skip.
    ///
    /// AmpR because it is the audit's own failure scenario and the commonest
    /// real one — the numbering origin of an assembled plasmid is wherever the
    /// assembler cut the circle, so a full-length marker straddling base 1 is
    /// routine rather than exotic.
    fn shipped_ampr() -> (String, String) {
        let (all, _) = pl_features::Db::builtin();
        let db = all.reviewed();
        let r = db
            .records
            .iter()
            .find(|r| r.id == "PLF:0001")
            .expect("PLF:0001 is signed off and clears the taint gate");
        let raw = r.reference_nt.clone();
        let nt = String::from_utf8(raw).expect("bases are ASCII");
        assert_eq!(nt.len(), 861, "PLF:0001 changed length: {}", nt.len());
        (r.name.clone(), nt)
    }

    /// Deterministic filler DNA, so the fixtures below carry the same bases on
    /// every machine and every run.
    ///
    /// xorshift64, five lines, no dependency — `crates/` takes none and this
    /// binary matches them. A `SystemTime`-seeded generator here would make a
    /// failure unreproducible, and `fixture`'s own doc comment records what a
    /// test that fails at random costs: it teaches whoever reads the suite to
    /// re-run until green.
    fn filler(n: usize, seed: u64) -> String {
        let mut x = seed | 1;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 33) as usize % 4] as char
            })
            .collect()
    }

    /// A one-record circular GenBank file carrying exactly `seq`.
    fn circular_gb(name: &str, seq: &str) -> String {
        fixture(
            &format!("{name}.gb"),
            &format!(
                "LOCUS       {name}    {} bp    DNA     circular SYN 01-JAN-2026\n\
                 ORIGIN\n        1 {seq}\n//\n",
                seq.len()
            ),
        )
    }

    /// The reply line for the hit on `name`, or a panic showing the whole
    /// reply — which is the only useful failure message when the hit is the
    /// thing that went missing.
    fn hit_line<'a>(text: &'a str, name: &str) -> &'a str {
        text.lines()
            .find(|l| l.contains("% identity") && l.contains(name))
            .unwrap_or_else(|| panic!("no hit on {name} in {text:?}"))
    }

    /// The `start..end` a hit line opens with.
    fn range_of(line: &str) -> (u64, u64) {
        let head = line.split(' ').next().expect("a first field");
        let (a, b) = head
            .split_once("..")
            .unwrap_or_else(|| panic!("no range at the head of {line:?}"));
        (
            a.parse().unwrap_or_else(|_| panic!("start of {line:?}")),
            b.parse().unwrap_or_else(|_| panic!("end of {line:?}")),
        )
    }

    /// PROVEN TO FAIL at f0e4a6f: the `annotate` tool's hit format string
    /// filled its one trailing slot from `is_fragment` alone and read
    /// `wraps_origin` nowhere, and the reply's only preamble was
    /// `first_record_only`, which is empty for a single-record file. So a
    /// full-length AmpR straddling base 1 of a 1,461 bp circle crossed the
    /// process boundary as the bare pair `1062..400` — start greater than end,
    /// with no note, no molecule length and no topology. An assistant either
    /// relays "1062 to 400" or normalises it to "400 to 1062", the only reading
    /// that parses as an interval, and that arc holds none of the 861 bases the
    /// feature occupies. At f0e4a6f two of the three assertions below fail —
    /// `1461 bp circular` and `, crosses origin`. The `start > end` one is the
    /// premise and not the claim: it holds at f0e4a6f too, because the
    /// annotator was always right and only the rendering was not, and it is
    /// here so that a fixture which quietly stopped wrapping cannot leave this
    /// test passing on an empty condition.
    ///
    /// TO RE-BREAK IT: in the `"annotate"` arm of [`run`], delete the
    /// `if f.wraps_origin { hedges.push_str(", crosses origin"); }` statement.
    /// (Deleting the `note.push(head);` a few lines above it re-breaks the
    /// header half on its own.)
    ///
    /// # Why a real record and not a synthetic one
    ///
    /// `crates/pl-features/src/annotate.rs`'s own
    /// `a_feature_spanning_the_origin_of_a_circle_is_found_whole` proves the
    /// same shape against a hand-built database, and proves it at the level of
    /// the `Annotation` struct — where the flag was never in doubt. What was in
    /// doubt is whether the flag survives being turned into text and handed to
    /// another process, and that question can only be asked of the database the
    /// server actually searches.
    #[test]
    fn a_hit_across_the_origin_says_so_across_the_process_boundary() {
        let (name, amp) = shipped_ampr();
        // The last 461 bases of AmpR at the start of the file and the first 400
        // at the end, so the gene runs across base 1 exactly as it does on a
        // plasmid the assembler happened to linearise inside the marker.
        let mid = filler(600, 0x5157_2026_0813);
        let seq = format!("{}{mid}{}", &amp[400..], &amp[..400]);
        assert_eq!(seq.len(), 1461);
        let path = circular_gb("wrapped", &seq);
        let text = call_tool("annotate", vec![("path", s(path))]);
        assert!(
            text.contains("1461 bp circular"),
            "no length or topology to read the range against: {text}"
        );
        let line = hit_line(&text, &name);
        let (start, end) = range_of(line);
        assert!(
            start > end,
            "the fixture did not produce a wrapped hit, so this test proves \
             nothing: {line}"
        );
        assert!(
            line.contains(", crosses origin"),
            "a reversed range crossed the boundary with nothing to explain it: \
             {line}"
        );
    }

    /// The control for
    /// [`a_hit_across_the_origin_says_so_across_the_process_boundary`], and the
    /// half that makes the pair falsifiable in both directions: the same
    /// marker, the same filler and the same 1,461 bp circumference, with the
    /// marker moved clear of base 1.
    ///
    /// PROVEN TO FAIL against the obvious wrong fix — appending
    /// ", crosses origin" unconditionally, or keying it on anything other than
    /// `Annotation::wraps_origin` — which the wrapped test alone cannot
    /// distinguish from the right one. A wrap note on a feature that does not
    /// wrap sends a reader looking for bases that are not there, which is the
    /// same class of harm in the other direction.
    ///
    /// TO RE-BREAK IT: in the `"annotate"` arm of [`run`], change
    /// `if f.wraps_origin` to `if true` (or drop the `if` and push the string
    /// unconditionally).
    #[test]
    fn a_hit_that_does_not_cross_the_origin_is_not_said_to() {
        let (name, amp) = shipped_ampr();
        let f = filler(600, 0x5157_2026_0813);
        let seq = format!("{}{amp}{}", &f[..300], &f[300..]);
        assert_eq!(seq.len(), 1461);
        let path = circular_gb("interior", &seq);
        let text = call_tool("annotate", vec![("path", s(path))]);
        assert!(text.contains("1461 bp circular"), "{text}");
        let line = hit_line(&text, &name);
        let (start, end) = range_of(line);
        assert!(start < end, "the control wrapped after all: {line}");
        assert!(
            !line.contains("crosses origin"),
            "a wrap note on a feature that does not wrap: {line}"
        );
    }

    /// PROVEN TO FAIL at f0e4a6f: `Annotation::via_protein` was read nowhere in
    /// this crate, so a marker found *only* by six-frame translation — i.e. one
    /// whose nucleotides have been rewritten past the 96% identity gate, which
    /// is what "codon-optimised" means — was reported in exactly the same words
    /// as a nucleotide-identical one. The `100.0% identity` on that line is a
    /// protein identity, and without the qualifier a reader designing a probe,
    /// a diagnostic digest or an allele-specific primer against those
    /// coordinates has been told the bases match when only the residues do.
    /// `pl annotate` appends "  via protein"; this reply did not.
    ///
    /// TO RE-BREAK IT: in the `"annotate"` arm of [`run`], delete the
    /// `if f.via_protein { hedges.push_str(", via protein"); }` statement.
    #[test]
    fn a_marker_found_only_by_its_protein_says_which_alphabet_matched() {
        let (name, amp) = shipped_ampr();
        // Recode AmpR by choosing the LAST synonymous codon available for each
        // residue, the same construction
        // `crates/pl-features/src/annotate.rs`'s
        // `a_codon_optimised_gene_is_found_by_its_protein` uses: the protein is
        // untouched and the nucleotides look nothing like the reference, so the
        // DNA route cannot reach it and the translated route must.
        let code = pl_core::translate::TABLE11;
        // 861 bases is 287 codons and the last of them is the stop, which
        // `Code::translate` emits as `*` rather than truncating at.
        let full = code.translate(amp.as_bytes());
        let protein: Vec<u8> = match full.strip_suffix(b"*") {
            Some(p) => p.to_vec(),
            None => full.clone(),
        };
        assert_eq!(protein.len(), 286, "PLF:0001 is a 286-residue protein");
        let mut cds = String::new();
        for aa in protein.iter().copied() {
            let mut chosen = None;
            for b1 in b"TCAG" {
                for b2 in b"TCAG" {
                    for b3 in b"TCAG" {
                        let c = [*b1, *b2, *b3];
                        if code.codon(&c) == aa {
                            chosen = Some(c);
                        }
                    }
                }
            }
            let c = chosen.expect("every residue of a real protein has a codon");
            cds.push_str(std::str::from_utf8(&c).expect("a codon is ASCII"));
        }
        assert_eq!(code.translate(cds.as_bytes()), protein);
        let f = filler(800, 0x5654_2026_0813);
        let path = fixture(
            "recoded.fa",
            &format!(">recoded\n{}{cds}{}\n", &f[..400], &f[400..]),
        );
        let text = call_tool("annotate", vec![("path", s(path))]);
        let line = hit_line(&text, &name);
        assert!(
            line.contains(", via protein"),
            "a translated-only hit reads as a nucleotide identification: {line}"
        );
        // And the control on the same line: a recoded gene is still whole, so
        // the qualifier that IS printed today must not have quietly become the
        // one being asserted.
        assert!(!line.contains(", fragment"), "{line}");
    }

    #[test]
    fn the_methods_tool_returns_text_with_limits_in_it() {
        let r = req(r#"{"jsonrpc":"2.0","id":6,"method":"tools/call",
                "params":{"name":"methods","arguments":{"topic":"goldengate"}}}"#)
        .unwrap();
        let text = r
            .get("result")
            .unwrap()
            .get("content")
            .unwrap()
            .as_array()
            .unwrap()[0]
            .get("text")
            .unwrap()
            .as_str()
            .unwrap();
        assert!(text.contains("Limits:"), "{text}");
        assert!(text.contains("no fidelity percentage"), "{text}");
    }

    /// A temperature with no model behind it is not a result somebody can put
    /// in a paper — and, until 2026-08-13, only the model half of that sentence
    /// was checked.
    ///
    /// PROVEN TO FAIL at f0e4a6f: not as shipped, but against three mutations
    /// that f0e4a6f's version of this test passes, which is the same defect.
    /// Its assertions were `starts_with("Method:")` and
    /// `contains("GTAAAACGACGGCCAGT")`, and **both branches of the handler open
    /// by echoing the oligo** — `"{o}  {:.1} C  ({} nt)"` on success and
    /// `"{o}  cannot be computed: {e:?}"` on failure. So the second assertion
    /// was satisfied by the input coming back, not by an answer, and nothing
    /// anywhere looked at `Tm::tm`. Green under all three of: dropping the
    /// number from the format string; swapping the match arms so every oligo
    /// takes the error path; and substituting `t.gc_percent`, `t.dh` or `t.ds`,
    /// all `f64`, all of which fill `{:.1}` without a compile error and one of
    /// which — `gc_percent` for the M13 forward primer — prints a thoroughly
    /// plausible 52.9 "C" that a bench scientist would set a thermocycler from.
    /// The number is pinned on the CLI (`bins/pl/tests/cli.rs`) and inside
    /// `pl-thermo`, but neither of those touches the `format!` literal that is
    /// unique to this surface, and this is the one shipped surface whose output
    /// a user never reads directly: they read an assistant's paraphrase of it.
    ///
    /// The expected lines are built **from the model**, not written down as
    /// 57.8 and 38.9, so the assertion cannot drift away from the
    /// implementation the way a transcribed constant does — if `pl-thermo`'s
    /// parameters legitimately change, this test follows them, and if the MCP
    /// handler stops printing what the model says, it does not.
    ///
    /// TO RE-BREAK IT: in the `"melting_temperature"` arm of [`run`], change
    /// `t.tm` to `t.gc_percent` in the success `format!`.
    #[test]
    fn a_tm_request_reports_the_method_alongside_the_number() {
        let r = req(
            r#"{"jsonrpc":"2.0","id":7,"method":"tools/call",
                "params":{"name":"melting_temperature","arguments":{"oligos":"GTAAAACGACGGCCAGT, ACGT"}}}"#,
        )
        .unwrap();
        let text = r
            .get("result")
            .unwrap()
            .get("content")
            .unwrap()
            .as_array()
            .unwrap()[0]
            .get("text")
            .unwrap()
            .as_str()
            .unwrap();
        let method = pl_thermo::Method::default();
        // Named, so the reply cannot claim one model and compute another.
        let head = format!("Method: {}", method.describe());
        assert_eq!(text.lines().next(), Some(head.as_str()), "{text}");
        // M13 forward, and a 4-mer that is above `pl_thermo`'s two-base floor
        // and so must take the success branch as well — the error branch is the
        // one the old assertions could not tell apart from a result.
        let m13 = b"GTAAAACGACGGCCAGT";
        let long = pl_thermo::tm(m13, &method).expect("M13 forward has a Tm");
        let short = pl_thermo::tm(b"ACGT", &method).expect("a computable 4-mer");
        let first = format!("GTAAAACGACGGCCAGT  {:.1} C  (17 nt)", long.tm);
        let second = format!("ACGT  {:.1} C  (4 nt)", short.tm);
        assert!(text.contains(first.as_str()), "want {first:?} in {text:?}");
        assert!(
            text.contains(second.as_str()),
            "want {second:?} in {text:?}"
        );
        assert!(
            !text.contains("cannot be computed"),
            "both oligos are computable and one was refused: {text}"
        );
    }

    /// A 1,300 bp record with a PvuII site every hundred bases: 13 cuts, and
    /// 14 fragments once linear.
    fn thirteen_cutter() -> String {
        let unit = format!("CAGCTG{}", "A".repeat(94));
        fixture("many-cuts.fa", &format!(">many\n{}\n", unit.repeat(13)))
    }

    #[test]
    fn a_digest_that_lists_only_some_of_its_fragments_says_so() {
        // Both lists stop at eight. The cut count made the position truncation
        // inferable; the fragment count was never stated at all, so an
        // assistant asked what the gel would look like reported eight bands
        // for a digest that gives fourteen — a partial pattern that reads as
        // complete.
        let text = call_tool(
            "digest",
            vec![("path", s(thirteen_cutter())), ("enzymes", s("PvuII"))],
        );
        assert!(text.contains("13 cut(s)"), "{text}");
        assert!(text.contains("first 8 of 13 shown"), "{text}");
        assert!(text.contains("14 fragment(s)"), "{text}");
        assert!(text.contains("largest 8 of 14 shown"), "{text}");
    }

    #[test]
    fn a_digest_short_enough_to_show_whole_claims_no_truncation() {
        // The control. A note on a complete list would be its own lie, and an
        // assistant would hedge an answer that needs no hedging.
        let path = fixture("one-cut.fa", ">one\nAAAACAGCTGAAAA\n");
        let text = call_tool("digest", vec![("path", s(path)), ("enzymes", s("PvuII"))]);
        assert!(text.contains("1 cut(s)"), "{text}");
        assert!(text.contains("2 fragment(s)"), "{text}");
        assert!(!text.contains("shown)"), "{text}");
    }

    #[test]
    fn a_genetic_code_outside_a_byte_is_refused_rather_than_wrapped() {
        // `as u8` truncated to the low byte, so 267 became 11 and -243 became
        // 13 — both real NCBI codes. The guard never fired, and the ORFs came
        // back computed under a genetic code the caller did not ask for. 300
        // did reach the error and named 44, a number nobody sent.
        let path = fixture("orf.fa", ">x\nATGAAACCCGGGTAA\n");
        for n in [267.0, -243.0, 300.0] {
            let text = call_tool(
                "open_reading_frames",
                vec![("path", s(path.clone())), ("table", Value::Number(n))],
            );
            assert!(
                text.starts_with("no NCBI code") && text.contains(&format!("{}", n as i64)),
                "table {n} gave {text}"
            );
        }
        // 1e19 used to reach the same message, which then named
        // 9,223,372,036,854,775,807 — `n as i64` saturating to `i64::MAX`, a
        // number nobody sent. Past 2^53 a JSON number no longer identifies a
        // particular integer, so it is refused as out of range instead of being
        // echoed back as though it did.
        let text = call_tool(
            "open_reading_frames",
            vec![("path", s(path)), ("table", Value::Number(1e19))],
        );
        assert!(text.contains("table is out of range"), "{text}");
        assert!(!text.contains("9223372036854775807"), "{text}");
    }

    #[test]
    fn a_real_genetic_code_is_still_accepted_and_named() {
        // The control for the check above: narrowing was wrong, refusing
        // everything would be worse.
        let path = fixture("orf.fa", ">x\nATGAAACCCGGGTAA\n");
        for n in [1.0, 2.0, 11.0, 33.0] {
            let text = call_tool(
                "open_reading_frames",
                vec![("path", s(path.clone())), ("table", Value::Number(n))],
            );
            assert!(
                text.starts_with(&format!("table {} — ", n as i64)),
                "{text}"
            );
        }
    }

    #[test]
    fn a_min_aa_that_is_not_a_length_is_refused_rather_than_finding_nothing() {
        // `-1 as usize` is 18,446,744,073,709,551,615, which no ORF can reach.
        let path = fixture("orf.fa", ">x\nATGAAACCCGGGTAA\n");
        let text = call_tool(
            "open_reading_frames",
            vec![("path", s(path)), ("min_aa", Value::Number(-1.0))],
        );
        assert!(
            text.contains("min_aa must be zero or more, not -1"),
            "{text}"
        );
    }

    #[test]
    fn an_orf_search_that_finds_nothing_says_so_rather_than_stopping_at_the_header() {
        // The reply used to be the table header alone — byte-identical to a
        // molecule that genuinely has no ORF, with no echo of the threshold
        // actually used. An assistant reads that as "this plasmid has no open
        // reading frames", which is a claim about the molecule.
        let path = fixture("orf.fa", ">x\nATGAAACCCGGGTAA\n");
        let text = call_tool(
            "open_reading_frames",
            vec![("path", s(path)), ("min_aa", Value::Number(1000.0))],
        );
        assert!(text.contains("no ORF of 1000 aa or more"), "{text}");
    }

    /// 60 bp of ordinary sequence, used both ways round.
    const SIXTY: &str = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCG";

    fn revcomp(seq: &str) -> String {
        String::from_utf8(pl_core::reverse_complement(seq.as_bytes())).expect("ASCII")
    }

    #[test]
    fn one_linear_duplex_written_either_way_round_gets_one_checksum() {
        // The tool's own description promises a checksum that is "the same for
        // the same molecule however it was rotated or which strand was written
        // first". The linear branch returned `lsseguid`, which covers ONE
        // STRAND and is not strand-invariant by construction, so two files
        // holding the same duplex — one written as the reverse complement of
        // the other — came back with different checksums under a description
        // saying they could not. FASTA declares no topology and loads as
        // linear, so this was the branch the commonest input took, and an
        // assistant relayed "these are two different molecules".
        let fwd = call_tool(
            "checksum",
            vec![("path", s(fixture("fwd.fa", &format!(">f\n{SIXTY}\n"))))],
        );
        let rev = call_tool(
            "checksum",
            vec![(
                "path",
                s(fixture("rev.fa", &format!(">r\n{}\n", revcomp(SIXTY)))),
            )],
        );
        let duplex = |t: &str| {
            t.lines()
                .find(|l| l.starts_with("ldseguid="))
                .unwrap_or_else(|| panic!("no duplex checksum in {t:?}"))
                .to_string()
        };
        assert_eq!(
            duplex(&fwd),
            duplex(&rev),
            "one duplex, two checksums:\n{fwd}\n---\n{rev}"
        );
        // The single-strand value is still offered and still differs — it has
        // to carry the qualifier the terminal prints, or it reads as the
        // molecule's identity.
        assert!(fwd.contains("(this strand alone)"), "{fwd}");
        assert_ne!(
            fwd.lines().find(|l| l.starts_with("lsseguid=")),
            rev.lines().find(|l| l.starts_with("lsseguid=")),
        );
        // The SEGUID string carries its own prefix; a second one made
        // "lsseguid: lsseguid=…".
        assert!(!fwd.contains("lsseguid: lsseguid="), "{fwd}");
        assert!(!fwd.contains("ldseguid: ldseguid="), "{fwd}");
    }

    #[test]
    fn a_circular_checksum_is_still_the_rotation_invariant_one() {
        // The control. The circular branch was right and must stay right.
        let gb = |name: &str, seq: &str| {
            fixture(
                name,
                &format!(
                    "LOCUS       c                       60 bp    DNA     circular SYN 01-JAN-2026\n\
                     ORIGIN\n        1 {seq}\n//\n"
                ),
            )
        };
        let fwd = call_tool("checksum", vec![("path", s(gb("cf.gb", SIXTY)))]);
        let rev = call_tool("checksum", vec![("path", s(gb("cr.gb", &revcomp(SIXTY))))]);
        let cd = |t: &str| {
            t.lines()
                .find(|l| l.starts_with("cdseguid="))
                .unwrap_or_else(|| panic!("no circular checksum in {t:?}"))
                .to_string()
        };
        assert_eq!(cd(&fwd), cd(&rev), "{fwd}\n---\n{rev}");
    }

    #[test]
    fn a_lowercase_record_is_checksummed_rather_than_refused() {
        // SEGUID is defined over uppercase DNA and `Molecule::seq` is
        // case-preserved, so a stock NCBI download — `ORIGIN` is written in
        // lowercase — came back as an `isError` reply reading "no checksum for
        // this sequence: NotInAlphabet('g')", an error about letter case
        // presented as the molecule having no checksum. `pl checksum`
        // upper-cases and says how many bases it touched.
        let path = fixture(
            "lower.gb",
            &format!(
                "LOCUS       l                       60 bp    DNA     linear   SYN 01-JAN-2026\n\
                 ORIGIN\n        1 {}\n//\n",
                SIXTY.to_lowercase()
            ),
        );
        let (text, failed) = call_tool_full("checksum", vec![("path", s(path))]);
        assert!(!failed, "a lowercase record has a checksum: {text}");
        assert!(text.contains("ldseguid="), "{text}");
        assert!(
            text.contains("60 lowercase base(s) upper-cased"),
            "the fold has to be stated, not silent: {text}"
        );
    }

    /// Three FASTA records in one file: one EcoRI site, then three, then none.
    fn three_records() -> String {
        let a = format!("GAATTC{}", "A".repeat(54));
        let b = format!("GAATTC{a14}GAATTC{a14}GAATTC{a14}", a14 = "A".repeat(14));
        let c = "ACGT".repeat(15);
        fixture("multi.fa", &format!(">recA\n{a}\n>recB\n{b}\n>recC\n{c}\n"))
    }

    /// PROVEN TO FAIL, twice, each time the reach of this test was widened.
    /// Deriving the tool list from `tool_list()` caught `sequence_statistics`
    /// answering about record 1 and `design_primers` dropping the note on its
    /// refusal path. Looking for `file` and `reference` as well as `path` --
    /// three tools named their file argument something this never asked for --
    /// caught the third: `plan_mutation answered about record 1 as though it
    /// were the file: no CDS feature, so there is no protein to change`, when
    /// record 2 of that file may annotate one.
    ///
    /// The pattern across all three is the same and worth naming: the bug was
    /// never in the tool that the test's name promised to cover. It was in the
    /// tool the test could not reach, and each widening found one.
    #[test]
    fn a_file_holding_more_than_one_record_says_so_on_every_tool() {
        // `load_with_report` returns the report and the shared closure bound it
        // to `_`, so every path tool answered about record 1 as though it were
        // the file. "EcoRI: 1 cut(s)" is true of record 1 and false of the file
        // -- record 2 has three sites -- and an assistant relayed "EcoRI is a
        // single cutter in this plasmid". The CLI prints the count on every one
        // of the matching verbs.
        //
        // THE LIST IS DERIVED, not written out. It was written out, and it
        // stopped at the five tools that existed the day it was written:
        // `sequence_statistics` arrived later, bound its report to `_report`,
        // and answered about record 1 silently -- this very bug, reintroduced
        // in a tool whose name this test did not hold, while the test went on
        // passing and claiming in its own name to cover every tool. It now
        // walks `tool_list()`, so a path tool added tomorrow is either covered
        // or named as uncovered.
        let path = three_records();
        for decl in tool_list() {
            let name = decl
                .get("name")
                .and_then(Value::as_str)
                .expect("every tool is declared with a name")
                .to_string();
            // WHICH ARGUMENT TAKES THE FILE. It was `path` and nothing else,
            // and `path` is not what three of these call it: `plan_mutation`
            // takes `file`, `compare_molecules` and `verify_clone` take
            // `reference`. All three were skipped in silence by a test whose
            // name claims every tool -- the same shape of gap as the
            // hand-written list this loop replaced, one level further in. All
            // three do carry the note; nothing had been checking that they
            // still did.
            let props = decl.get("inputSchema").and_then(|s| s.get("properties"));
            let slot = ["path", "file", "reference"]
                .into_iter()
                .find(|k| props.and_then(|p| p.get(k)).is_some());
            let Some(slot) = slot else {
                // A tool that reads no single file has no record count to
                // carry. The three are named here rather than skipped by
                // absence: `methods` reads nothing, `melting_temperature`
                // takes bases directly, and `search_library` reads a whole
                // folder and reports every record in it, so "this file holds 3
                // records" would be a sentence about the wrong thing.
                assert!(
                    matches!(
                        name.as_str(),
                        "methods" | "melting_temperature" | "search_library"
                    ),
                    "{name} names its file argument something this guard does not look for, \
                     and is not one of the tools that reads no file. Call it `path`, or add \
                     it to the list above and say why it reads none."
                );
                continue;
            };
            // What each one needs BESIDES the file to get far enough to answer.
            let extra: Vec<(&str, Value)> = match name.as_str() {
                "read_molecule" | "checksum" | "annotate" | "sequence_statistics" => vec![],
                // Both sides are the same three-record file, so whichever one
                // the note is dropped for, it is dropped here.
                "compare_molecules" => vec![("query", s(path.clone()))],
                "plan_mutation" => vec![("residue", Value::Number(1.0))],
                // Bases, not a path: `reads` takes .ab1 files.
                "verify_clone" => vec![("read_sequence", s("ACGTACGTACGTACGTACGTACGT"))],
                "digest" | "simulate_gel" => vec![("enzymes", s("EcoRI"))],
                "open_reading_frames" => vec![("min_aa", Value::Number(1.0))],
                "find_motif" => vec![("motif", s("GAATTC"))],
                "primer_sites" => vec![("primers", s("GAATTCAAAAAAAAAAAAAA"))],
                "design_primers" => vec![("region", s("10..40"))],
                // An .ab1 holds ONE trace. There is no record count to carry
                // because `load_with_report` never runs for it -- this tool
                // reads its bytes with `pl_abif::parse`. The exemption is
                // written here rather than left as an absence so that it has to
                // be re-justified if that ever changes.
                "read_trace" => continue,
                other => panic!(
                    "{other} takes a file and this test does not know how to drive it. \
                     Add it above -- or, if it reads something other than a sequence file, \
                     exempt it and say why. Leaving it out is how `sequence_statistics` \
                     went three releases answering about record 1 in silence."
                ),
            };
            let mut all = vec![(slot, s(path.clone()))];
            all.extend(extra);
            let text = call_tool(&name, all);
            assert!(
                text.contains("this file holds 3 records"),
                "{name} answered about record 1 as though it were the file: {text}"
            );
        }
        // And the digest answer it qualifies is still the record-1 one.
        let text = call_tool("digest", vec![("path", s(path)), ("enzymes", s("EcoRI"))]);
        assert!(text.contains("1 cut(s)"), "{text}");
    }

    #[test]
    fn a_single_record_file_is_not_told_it_holds_more() {
        // The control. A note on a file that lost nothing would be its own lie.
        let text = call_tool(
            "read_molecule",
            vec![("path", s(fixture("one.fa", &format!(">one\n{SIXTY}\n"))))],
        );
        assert!(!text.contains("records"), "{text}");
    }

    #[test]
    fn an_enzyme_the_table_does_not_hold_is_refused_rather_than_reported_as_no_cuts() {
        // The requested names were only ever used to filter `digest_all`'s
        // output, so a name absent from the 58 matched nothing and the empty
        // result was reported as "no cuts" — a claim about the molecule
        // manufactured out of a gap in the database. DpnI is the case that
        // bites: GATC is in essentially every plasmid, it is the standard
        // post-PCR template-removal step, and it is not in the table. The
        // fixture below physically contains three GATC and three GGCC sites.
        let path = fixture(
            "sites.fa",
            ">sites\nGGCCTTTTGATCAAAAGGCCTTTTGATCAAAAGGCCTTTTGATCAAAAGAATTCTTTTAAAA\n",
        );
        for name in ["DpnI", "HaeIII", "EcoR1"] {
            let (text, failed) = call_tool_full(
                "digest",
                vec![("path", s(path.clone())), ("enzymes", s(name))],
            );
            assert!(failed, "{name} was not refused: {text}");
            assert!(text.contains(name), "{text}");
            assert!(
                !text.contains("no cuts"),
                "an unknown name became a negative result: {text}"
            );
        }
        // Every miss is named at once, so three typos need one round trip.
        let (text, _) = call_tool_full(
            "digest",
            vec![
                ("path", s(path.clone())),
                ("enzymes", s("DpnI, HaeIII, EcoRI")),
            ],
        );
        assert!(text.contains("DpnI") && text.contains("HaeIII"), "{text}");
        // The control: a name the table DOES hold, with no site here, is still
        // "no cuts", and one with a site still cuts.
        let (text, failed) = call_tool_full(
            "digest",
            vec![("path", s(path.clone())), ("enzymes", s("NotI"))],
        );
        assert!(!failed && text == "no cuts", "{text}");
        let text = call_tool("digest", vec![("path", s(path)), ("enzymes", s("EcoRI"))]);
        assert!(text.contains("EcoRI: 1 cut(s)"), "{text}");
    }

    /// A GenBank record declaring 5,386 bp with an `ORIGIN` that carries none.
    /// Real and common — see `pl_core::Molecule::declared_len`.
    fn declared_but_absent() -> String {
        fixture(
            "absent.gb",
            "LOCUS       pBIG                  5386 bp    DNA     circular SYN 01-JAN-2026\n\
             FEATURES             Location/Qualifiers\n\
             \x20    CDS             100..900\n\
             ORIGIN      \n//\n",
        )
    }

    #[test]
    fn a_record_that_declares_a_length_and_ships_no_bases_is_not_zero_bp() {
        // `m.seq.len()` counts bases present, so a 5,386 bp plasmid whose file
        // carries no sequence was described as "0 bp circular" — the same class
        // of claim the GC field of that very line refuses to make. `pl info`
        // prints the declared length and says the bases are missing.
        let path = declared_but_absent();
        let text = call_tool("read_molecule", vec![("path", s(path.clone()))]);
        assert!(
            text.contains("5386 bp DECLARED, but this file carries no bases"),
            "{text}"
        );
        assert!(!text.starts_with("0 bp"), "{text}");
        // And a digest of nothing is not "no cuts": `pl digest` exits with this
        // sentence rather than answering.
        let (text, failed) = call_tool_full("digest", vec![("path", s(path))]);
        assert!(failed, "a digest of no bases succeeded: {text}");
        assert!(text.contains("no bases to digest"), "{text}");
    }

    #[test]
    fn a_standalone_annotation_track_is_not_described_as_zero_bp_linear() {
        // UGENE exports these: features, no ORIGIN, and no bp field or topology
        // word on the LOCUS line. It was reported as "0 bp linear", asserting
        // both a length the features contradict and a topology the file never
        // gave.
        let path = fixture(
            "track.gb",
            "LOCUS       Annotations                                             19-MAR-2018\n\
             FEATURES             Location/Qualifiers\n\
             \x20    CDS             242..1015\n\
             \x20    CDS             complement(1118..1951)\n//\n",
        );
        let text = call_tool("read_molecule", vec![("path", s(path))]);
        assert!(text.contains("annotation track"), "{text}");
        assert!(text.contains("1951 bp"), "{text}");
        assert!(
            !text.contains("linear"),
            "a topology nothing declared: {text}"
        );
    }

    #[test]
    fn an_argument_of_the_wrong_json_type_is_refused_rather_than_silently_defaulted() {
        // `as_i64().unwrap_or(30)` reads "absent" and "present but unreadable"
        // as the same thing, so `{"min_aa": "1000"}` — a number written as a
        // string, a routine tool-call artifact — silently became the default 30
        // and the caller was handed a 121 aa ORF for a 1,000 aa request.
        let path = fixture(
            "orf371.fa",
            &format!(">x\nATG{}TAAAAAAA\n", "GCC".repeat(120)),
        );
        for bad in [s("1000"), Value::Number(1000.5), Value::Bool(true)] {
            let (text, failed) = call_tool_full(
                "open_reading_frames",
                vec![("path", s(path.clone())), ("min_aa", bad.clone())],
            );
            assert!(failed, "min_aa {bad:?} was accepted: {text}");
            assert!(text.contains("min_aa must be a whole number"), "{text}");
        }
        let (text, failed) = call_tool_full(
            "open_reading_frames",
            vec![("path", s(path.clone())), ("table", s("2"))],
        );
        assert!(failed, "{text}");
        assert!(text.contains("table must be a whole number"), "{text}");
        // Omitted is still the default, and a real value still works.
        let text = call_tool("open_reading_frames", vec![("path", s(path.clone()))]);
        assert!(text.contains("min 30 aa"), "{text}");
        let text = call_tool(
            "open_reading_frames",
            vec![("path", s(path)), ("min_aa", Value::Number(1000.0))],
        );
        assert!(text.contains("no ORF of 1000 aa or more"), "{text}");
    }

    #[test]
    fn a_reply_that_lists_orfs_still_names_the_threshold_it_used() {
        // The threshold appeared only in the "no ORF of N aa or more" line,
        // which fires only when nothing was found — so the one case where a
        // substituted default could be caught was the one case it could not
        // reach. An assistant handed a list of ORFs had nothing to check the
        // request against.
        let path = fixture("orf.fa", ">x\nATGAAACCCGGGTAA\n");
        let text = call_tool(
            "open_reading_frames",
            vec![("path", s(path)), ("min_aa", Value::Number(2.0))],
        );
        assert!(text.contains("min 2 aa"), "{text}");
        assert!(text.contains(" aa, "), "an ORF was listed: {text}");
    }

    #[test]
    fn an_orf_that_laps_a_circular_molecule_reports_its_real_length() {
        // `start..end` is the ORF's extent only while `Orf::laps` is zero. On a
        // 19 bp circle a 33-base ORF reports start 5, end 18 — an inclusive
        // range of 14 bases, with start < end so nothing looks wrong — and the
        // line crossed the boundary reading as the ORF's full extent. A reader
        // who slices those coordinates gets 14 bases of the wrong sequence.
        let path = fixture(
            "tiny.gb",
            "LOCUS       tiny                    19 bp    DNA     circular SYN 01-JAN-2026\n\
             ORIGIN\n        1 CGTAATGCCTTTCCCTAAC\n//\n",
        );
        let text = call_tool(
            "open_reading_frames",
            vec![
                ("path", s(path)),
                ("table", Value::Number(1.0)),
                ("min_aa", Value::Number(1.0)),
            ],
        );
        let line = text
            .lines()
            .find(|l| l.starts_with("5..18"))
            .unwrap_or_else(|| panic!("no lapping ORF in {text:?}"));
        assert!(line.contains("10 aa"), "{line}");
        assert!(
            line.contains("33 bp"),
            "the range spans 14 bases and the ORF is 33: {line}"
        );
        assert!(
            line.contains("whole lap(s) short"),
            "nothing said the range is not the extent: {line}"
        );
    }

    #[test]
    fn an_orf_that_does_not_lap_says_nothing_about_laps() {
        // The control. A wrap note on an ORF that does not wrap would send a
        // reader looking for bases that are not there.
        let path = fixture("orf.fa", ">x\nATGAAACCCGGGTAA\n");
        let text = call_tool(
            "open_reading_frames",
            vec![("path", s(path)), ("min_aa", Value::Number(2.0))],
        );
        assert!(!text.contains("lap"), "{text}");
        assert!(text.contains("15 bp"), "4 aa and a stop: {text}");
    }
    // ---- find_motif ------------------------------------------------------

    /// PROVEN TO FAIL: with `"" => false` in place of `m.topology.is_circular()`
    /// in the `find_motif` arm — `a site that wraps the origin was not found:
    /// GAATTC (6 bp, palindromic) — both strands  --  46 bp circular, linear`
    /// then `no hits`. Note what the header says in that transcript: the file
    /// is circular and the search was linear.
    #[test]
    fn a_motif_spanning_the_origin_of_a_circle_is_found() {
        // The site is at 46,1,2,3,4,5: the G is the last base of the circle and
        // AATTC are the first five. A linear reading of these same bytes finds
        // nothing, and `no hits` is then a false statement about the plasmid
        // rather than a true one about the search. Every other verb on this
        // file reads the LOCUS line's `circular`; so must this.
        let seq = format!("AATTC{}G", "T".repeat(40));
        let path = circular_gb("wrapped", &seq);
        let text = call_tool(
            "find_motif",
            vec![("path", s(path.clone())), ("motif", s("GAATTC"))],
        );
        assert!(
            text.contains("1 hit(s)"),
            "a site that wraps the origin was not found: {text}"
        );
        assert!(text.contains("wraps the origin"), "{text}");
        // And the override is honoured in the direction that hides it, so a
        // caller who genuinely wants the linear reading can ask for it.
        let linear = call_tool(
            "find_motif",
            vec![
                ("path", s(path)),
                ("motif", s("GAATTC")),
                ("topology", s("linear")),
            ],
        );
        assert!(linear.contains("no hits"), "{linear}");
    }

    /// PROVEN TO FAIL: with `let total = hits.len() as u64;` after the capped
    /// search — `the count was the length of the shown list, not the number of
    /// hits: A (1 bp, not palindromic) — both strands  --  40 bp circular,
    /// circular` then `8 hit(s)`, for a sequence with forty.
    #[test]
    fn the_hit_count_is_the_whole_count_and_not_the_length_of_the_shown_list() {
        // "Is this guide RNA target unique" is answered by the COUNT, and the
        // list is capped at eight. A count taken from the capped list answers
        // "unique?" with the cap, which is the one number guaranteed not to be
        // the truth. `find_in_row_capped` visits every start whatever the cap,
        // so the number costs nothing.
        let path = circular_gb("many", &"A".repeat(40));
        let text = call_tool("find_motif", vec![("path", s(path)), ("motif", s("A"))]);
        assert!(
            text.contains("40 hit(s)"),
            "the count was the length of the shown list, not the number of hits: {text}"
        );
        assert!(
            text.contains("first 8 of 40 shown"),
            "the cap did not say it was a cap: {text}"
        );
    }

    // ---- primer_sites ----------------------------------------------------

    /// PROVEN TO FAIL: with the clause behind `bindings.len() > 1` — `two
    /// binding sites were listed without being called what they are: 60 bp
    /// linear, linear` then the two rows, and nothing naming them a problem.
    #[test]
    fn a_primer_binding_in_two_places_is_reported_as_not_specific() {
        // Two sites is the finding, and it does not survive being left for the
        // reader to infer from a row count: an assistant that reports a Tm and
        // a footprint for "the" site has answered a question about a primer
        // that has no one site.
        let arm = "ACGTACGTTGCAGTCAGTCA";
        let seq = format!("{arm}{}{arm}", "T".repeat(20));
        let path = fixture("twice.fa", &format!(">twice\n{seq}\n"));
        let text = call_tool("primer_sites", vec![("path", s(path)), ("primers", s(arm))]);
        assert!(text.contains("2 site(s)"), "{text}");
        assert!(
            text.contains("not specific to one place"),
            "two binding sites were listed without being called what they are: {text}"
        );
    }

    /// PROVEN TO FAIL: with `None => ", Tm -".into()` — `an imperfect
    /// footprint was given a bare dash where the reason belongs: 65 bp linear,
    /// linear` then a row reading `Tm -` beside `1 mismatch(es)`.
    #[test]
    fn a_mismatched_footprint_gets_no_tm_and_says_why() {
        // `Binding::tm` is `None` for a footprint carrying a mismatch because
        // the nearest-neighbour model describes a perfect duplex; its number
        // would come out too high, which is wrong in the direction that kills
        // the reaction. A dash says "we did not compute one" and leaves the
        // reader to assume rounding or a missing feature.
        let site = "ACGTACGTTGCAGTCAGTCAGGTAC";
        let path = fixture(
            "mism.fa",
            &format!(">mism\n{}{site}{}\n", "T".repeat(20), "T".repeat(20)),
        );
        // One base changed, eighth from the 5' end: the 3' seed is untouched so
        // the primer still anneals, and the footprint extends 5' through the
        // mismatch.
        let mut primer: Vec<u8> = site.bytes().collect();
        primer[7] = if primer[7] == b'A' { b'C' } else { b'A' };
        let primer = String::from_utf8(primer).expect("ascii");
        let text = call_tool(
            "primer_sites",
            vec![("path", s(path)), ("primers", s(primer))],
        );
        assert!(
            text.contains("mismatch(es)"),
            "the mismatch was not reported: {text}"
        );
        assert!(
            text.contains("no Tm: the footprint is not a perfect duplex"),
            "an imperfect footprint was given a bare dash where the reason belongs: {text}"
        );
    }

    // ---- simulate_gel ----------------------------------------------------

    /// PROVEN TO FAIL: with `if false` in place of `if g.is_merged()` — `two
    /// fragments a reader cannot tell apart were listed as if they were two
    /// bands: ... lane EcoRI` then `58.8 mm  998/1002` with nothing saying
    /// those are one band.
    #[test]
    fn fragments_that_co_migrate_are_reported_as_one_band() {
        // THE REASON THE TOOL EXISTS. 998 bp and 1002 bp are two rows in a
        // digest table and one band in a tube; a diagnostic digest chosen off
        // the table is then unreadable at the bench. The merged group is the
        // finding, not a formatting detail.
        let seq = format!("{}GAATTC{}", "A".repeat(997), "A".repeat(997));
        let path = fixture("halves.fa", &format!(">halves\n{seq}\n"));
        let text = call_tool(
            "simulate_gel",
            vec![("path", s(path)), ("enzymes", s("EcoRI"))],
        );
        assert!(
            text.contains("one band -- these will not separate"),
            "two fragments a reader cannot tell apart were listed as if they were two bands: {text}"
        );
        assert!(
            text.contains("hide in 1 band(s)"),
            "the count of hidden fragments is the number a band-counter needs: {text}"
        );
    }

    /// PROVEN TO FAIL: with `if false` in place of the `uncut_circle` guard —
    /// `an enzyme with no site in this plasmid was given a band: 3000 bp
    /// circular, circular   1% agarose, 1kb ladder, lane PacI` then
    /// `35.3 mm  3000`. The fixture is 3000 bp on purpose: at 300 bp the
    /// phantom band fell outside the gel's resolving range and was filtered
    /// out as too small, so the assertion that matters never fired and the
    /// test passed for the wrong reason.
    #[test]
    fn an_enzyme_that_does_not_cut_a_circle_gives_no_band_at_all() {
        // `fragments_from_cuts(&[], len, Circular)` returns one fragment of the
        // contour length, so an enzyme with no site drew a band — and an uncut
        // plasmid is supercoiled and does not run at its contour length
        // anyway. `pl gel` printed `34.1 mm 3180` for exactly this before the
        // rule moved into `pl_gel`.
        let path = circular_gb("nosite", &"GGCCGGCCGGCC".repeat(250));
        let text = call_tool(
            "simulate_gel",
            vec![("path", s(path)), ("enzymes", s("PacI"))],
        );
        assert!(
            !text.contains(" mm  "),
            "an enzyme with no site in this plasmid was given a band: {text}"
        );
        assert!(text.contains("does not cut this molecule"), "{text}");
        assert!(text.contains("supercoiling is not modelled"), "{text}");
    }

    /// PROVEN TO FAIL: with `if false` in place of `if !unknown.is_empty()` —
    /// `a mistyped enzyme came back as a statement about the plasmid: 800 bp
    /// linear, linear   1% agarose, 1kb ladder, lane EcoRI+Bogus` then `none
    /// of these enzymes cuts this molecule`, which is false of EcoRI here.
    #[test]
    fn an_unknown_enzyme_is_refused_rather_than_quietly_adding_no_cuts() {
        // A name the table does not hold contributes no cut positions, and an
        // empty lane is byte-identical to a true "this does not cut". DpnI is
        // the case that bites: it is the standard post-PCR template-removal
        // step and it is not in the built-in set.
        let path = fixture("plain.fa", &format!(">plain\n{}\n", "ACGT".repeat(200)));
        let (text, failed) = call_tool_full(
            "simulate_gel",
            vec![("path", s(path)), ("enzymes", s("EcoRI,Bogus"))],
        );
        assert!(
            failed,
            "a mistyped enzyme came back as a statement about the plasmid: {text}"
        );
        assert!(text.contains("no enzyme named Bogus"), "{text}");
    }

    /// PROVEN TO FAIL: with `let _ = sim.caveat();` in place of the push — `a
    /// modelled millimetre crossed the process boundary with nothing saying it
    /// was modelled: 1706 bp linear, linear   1% agarose, 1kb ladder, lane
    /// EcoRI` then `54.8 mm  1205` and nothing else.
    #[test]
    fn the_answer_says_the_positions_are_modelled_rather_than_measured() {
        // There is no terminal beside this reply to check against, so a number
        // that leaves here unqualified is one somebody will size an unknown
        // band off.
        let seq = format!("{}GAATTC{}", "A".repeat(500), "A".repeat(1200));
        let path = fixture("caveat.fa", &format!(">caveat\n{seq}\n"));
        let text = call_tool(
            "simulate_gel",
            vec![("path", s(path)), ("enzymes", s("EcoRI"))],
        );
        assert!(
            text.contains("not measured"),
            "a modelled millimetre crossed the process boundary with nothing saying it was modelled: {text}"
        );
        assert!(text.contains("not good enough"), "{text}");
    }

    // ---- read_trace ------------------------------------------------------

    /// PROVEN TO FAIL: with `match (false, t.edit_distance())` — `a trace a
    /// human had corrected came back as though the machine and the human
    /// agreed: 27 base(s), 0 ambiguous, mean quality 40.0` then the bases,
    /// with no line between them.
    #[test]
    fn an_edited_trace_says_so_and_returns_the_machine_call() {
        // An .ab1 can hold both call lists. Returning one while saying nothing
        // about the other is how a sequence nobody meant to be read gets read
        // — and which one is returned has to be stated, because the two differ
        // in most real traces.
        let machine = b"ACGTACGTACGTACGTACGTACGTACG";
        let human = b"ACGTACGTACGTACGTACGTACGTACA";
        let path = binary_fixture("edited.ab1", &ab1(machine, Some(&[40u8; 27]), Some(human)));
        let text = call_tool("read_trace", vec![("path", s(path))]);
        assert!(
            text.contains("a human edited 1 base(s)"),
            "a trace a human had corrected came back as though the machine and the human agreed: {text}"
        );
        assert!(text.contains("the machine's call"), "{text}");
        assert!(
            text.contains(std::str::from_utf8(machine).expect("ascii")),
            "the sequence returned was not the machine's: {text}"
        );
    }

    /// PROVEN TO FAIL: with `None => "mean quality 0.0".to_string()` — `a file
    /// with no quality values was given a mean of 0.0: 27 base(s), 0
    /// ambiguous, mean quality 0.0` then the bases.
    #[test]
    fn a_trace_with_no_quality_values_says_so_instead_of_reporting_a_mean() {
        // `None` is NO NUMBER. A mean of 0.0 is a claim that every base was
        // called at the worst possible confidence, which is the opposite of
        // "we do not know".
        let calls = b"ACGTACGTACGTACGTACGTACGTACG";
        let path = binary_fixture("bare.ab1", &minimal_ab1(calls, None));
        let text = call_tool("read_trace", vec![("path", s(path))]);
        assert!(
            text.contains("no quality values in this file"),
            "a file with no quality values was given a mean of 0.0: {text}"
        );
        assert!(!text.contains("mean quality"), "{text}");
    }

    // ---- search_library ---------------------------------------------------

    /// A folder holding `files`, for the one tool that reads a folder.
    ///
    /// Named per process and per call for the reason [`fixture`] is: several
    /// tests here build a library, `cargo test` runs them on several threads,
    /// and two of them sharing a directory would have one scanning while the
    /// other was still writing into it.
    fn library(files: &[(&str, &str)]) -> String {
        use std::sync::atomic::{AtomicUsize, Ordering};
        static NTH: AtomicUsize = AtomicUsize::new(0);
        let dir = std::env::temp_dir().join(format!(
            "pl-mcp-lib-{}-{}",
            std::process::id(),
            NTH.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&dir).expect("a temp directory");
        for (name, text) in files {
            let p = dir.join(name);
            if let Some(parent) = p.parent() {
                std::fs::create_dir_all(parent).expect("a temp subdirectory");
            }
            std::fs::write(&p, text).expect("a library file");
        }
        dir.display().to_string()
    }

    /// A FASTA record of `bases` under `name`.
    fn fa(name: &str, bases: &str) -> String {
        format!(">{name}\n{bases}\n")
    }

    /// PROVEN TO FAIL: with the motif dropped from the `Query` — `2 record(s)
    /// matched   has.fa#1  carrier  66 bp undeclared   none.fa#1  clean  66 bp
    /// undeclared --- 0 of 2 records searched`, so every record in the folder
    /// came back as carrying a site none of them was checked for.
    #[test]
    fn a_library_search_finds_the_record_carrying_the_site_and_not_the_others() {
        let dir = library(&[
            (
                "has.fa",
                &fa(
                    "carrier",
                    &format!("{}GAATTC{}", "A".repeat(30), "A".repeat(30)),
                ),
            ),
            ("none.fa", &fa("clean", &"ACGTTT".repeat(11))),
        ]);
        let text = call_tool(
            "search_library",
            vec![("folder", s(dir)), ("motif", s("GAATTC"))],
        );
        assert!(text.contains("1 record(s) matched"), "{text}");
        assert!(text.contains("carrier"), "{text}");
        assert!(
            !text.contains("clean"),
            "the record with no site was listed: {text}"
        );
        assert!(text.contains("1 hit(s) at 31±"), "{text}");
    }

    /// PROVEN TO FAIL: with the `if motif.is_some()` gate removed — `a search
    /// with no sequence criterion printed a coverage footer: ... 1 record(s)
    /// matched   pUC.fa#1  pUC  66 bp undeclared --- 0 of 2 records searched`.
    ///
    /// This is the gate [`pl_index::query::Coverage::describe`] asks every
    /// caller to apply and names as the one a third caller would have to repeat.
    #[test]
    fn a_name_search_does_not_report_that_nothing_was_searched() {
        let dir = library(&[
            ("pUC.fa", &fa("pUC", &"ACGTTT".repeat(11))),
            ("pET.fa", &fa("pET", &"TTGCAA".repeat(11))),
        ]);
        let text = call_tool(
            "search_library",
            vec![("folder", s(dir)), ("name", s("pUC"))],
        );
        assert!(text.contains("1 record(s) matched"), "{text}");
        assert!(text.contains("pUC"), "{text}");
        assert!(
            !text.contains("records searched"),
            "a search with no sequence criterion printed a coverage footer: {text}"
        );
    }

    /// PROVEN TO FAIL: with the no-criteria guard removed — `an empty query
    /// came back as a result: 2 record(s) in 2 file(s); no index to read, so
    /// every file was read -- 2 record(s) matched   pET.fa#1  pET  66 bp
    /// undeclared   pUC.fa#1  pUC  66 bp undeclared`, at `isError: false`.
    #[test]
    fn a_library_search_with_no_criteria_is_refused() {
        let dir = library(&[
            ("pUC.fa", &fa("pUC", &"ACGTTT".repeat(11))),
            ("pET.fa", &fa("pET", &"TTGCAA".repeat(11))),
        ]);
        let (text, failed) = call_tool_full("search_library", vec![("folder", s(dir))]);
        assert!(failed, "an empty query came back as a result: {text}");
        assert!(text.contains("at least one criterion"), "{text}");
        // The refusal has to name what CAN be asked, or it sends the caller
        // back to the schema to guess.
        for named in ["motif", "enzyme", "name", "text", "topology"] {
            assert!(
                text.contains(named),
                "the refusal does not name {named}: {text}"
            );
        }
    }

    /// PROVEN TO FAIL: with the index-saving line from `pl find`'s
    /// `open_library` copied into `scan_folder` — `the read-only server calls
    /// the index writer at line 1010; the documented promise that it cannot
    /// change a file is no longer true`.
    ///
    /// The companion to `no_tool_can_write_anything`, which holds the same
    /// promise by reading the tool *names*. A folder scan is the one place in
    /// this binary with a writer within reach: `pl find` saves the index it
    /// built, and copying that arm over would have brought the save with it.
    ///
    /// It reads **code**, not the whole file, and the comment lines are
    /// stripped for a reason that was not theoretical: `scan_folder`'s own
    /// documentation states the rule, naming the function it must not call, and
    /// the first version of this test failed on that sentence. A guard that
    /// cannot survive the prose explaining it is a guard nobody can keep.
    #[test]
    fn searching_a_library_never_saves_an_index() {
        const SELF: &str = include_str!("main.rs");
        // Assembled, so the needle does not appear in this file as itself.
        let needle = format!("pl_scan{}save(", "::");
        let offender = SELF
            .lines()
            .enumerate()
            .find(|(_, l)| !l.trim_start().starts_with("//") && l.contains(&needle));
        assert!(
            offender.is_none(),
            "the read-only server calls the index writer at line {}; the documented promise \
             that it cannot change a file is no longer true",
            offender.map(|(n, _)| n + 1).unwrap_or(0)
        );
    }

    /// PROVEN TO FAIL: with `report.incomplete` left unreported — `a walk that
    /// stopped early did not say the scan was incomplete: 1 record(s) in 1
    /// file(s); no index to read, so every file was read   1 file(s) could not
    /// be read:     <dir>/deep/deeper: deeper than --max-depth 1 -- GAATTC (6
    /// bp, palindromic) - both strands   no records matched --- 1 of 1 records
    /// searched`, at `isError: false`, where the record carrying the site was
    /// two levels down.
    ///
    /// Note what the transcript shows and the first version of this comment
    /// did not: the directory the bound stopped at is ALSO in the unreadable
    /// list, so the break does not hide the bound completely. `incomplete` is
    /// still the line that matters, because it is the one that says the result
    /// set is partial as a whole rather than naming one path, and because
    /// nothing was removed from the index on a truncated walk.
    #[test]
    fn a_walk_that_stopped_at_the_depth_bound_says_so() {
        let dir = library(&[
            ("top.fa", &fa("top", &"ACGTTT".repeat(11))),
            (
                "deep/deeper/buried.fa",
                &fa(
                    "buried",
                    &format!("{}GAATTC{}", "A".repeat(30), "A".repeat(30)),
                ),
            ),
        ]);
        let text = call_tool(
            "search_library",
            vec![
                ("folder", s(dir)),
                ("motif", s("GAATTC")),
                ("max_depth", Value::Number(1.0)),
            ],
        );
        // The CLI prints this on stderr. Across a stdio transport stderr goes
        // nowhere the caller can see, so "no records matched" would be the
        // whole reply and would read as searched-and-absent.
        assert!(
            text.contains("scan incomplete"),
            "a walk that stopped early did not say the scan was incomplete: {text}"
        );
        assert!(text.contains("not walked"), "{text}");
    }

    /// PROVEN TO FAIL: with `.take(4)` widened to `.take(99)` — `six positions
    /// were listed under a cap of four: ...  6 hit(s) at 1±, 21±, 41±, 61±,
    /// 81±, 101±`, with no ellipsis, so a record with four hundred sites would
    /// have printed four hundred positions into the reply.
    ///
    /// It does NOT prove that `hits_total` is used rather than `hits.len()`:
    /// `query::run` retains every hit until a million of them, so the two are
    /// equal for any library a test can build, and an assertion that they
    /// differ here would be one that cannot fail. `pl-index`'s own
    /// `query` tests build the million-hit case and check the count past the
    /// retention bound; this checks the display cap, which is the part this
    /// file decides.
    #[test]
    fn the_positions_listed_are_capped_and_the_count_beside_them_is_not() {
        let unit = format!("GAATTC{}", "A".repeat(14));
        let dir = library(&[("many.fa", &fa("many", &unit.repeat(6)))]);
        let text = call_tool(
            "search_library",
            vec![("folder", s(dir)), ("motif", s("GAATTC"))],
        );
        assert!(
            text.contains("6 hit(s)"),
            "the hit count was the length of the shown list: {text}"
        );
        // Four positions, then an honest ellipsis rather than silence.
        assert!(text.contains("1±, 21±, 41±, 61±, ..."), "{text}");
    }

    /// PROVEN TO FAIL: with the `absent && motif.is_none()` guard removed — `an
    /// inversion with nothing to invert answered: 2 record(s) in 2 file(s); no
    /// index to read, so every file was read -- 2 record(s) matched
    /// pET.fa#1  pET  66 bp undeclared   pUC.fa#1  pUC  66 bp undeclared`,
    /// which returns the whole library under a flag that reads as a filter.
    #[test]
    fn absent_without_a_motif_is_refused() {
        let dir = library(&[
            ("pUC.fa", &fa("pUC", &"ACGTTT".repeat(11))),
            ("pET.fa", &fa("pET", &"TTGCAA".repeat(11))),
        ]);
        let (text, failed) = call_tool_full(
            "search_library",
            vec![
                ("folder", s(dir)),
                ("name", s("p")),
                ("absent", Value::Bool(true)),
            ],
        );
        assert!(
            failed,
            "an inversion with nothing to invert answered: {text}"
        );
        assert!(text.contains("nothing here to invert"), "{text}");
    }

    /// PROVEN TO FAIL: with the enzyme's site replaced by its name — `byte 4 is
    /// \'I\', which is not an IUPAC nucleotide code and can never match`, which
    /// is the error `enzyme: "BsaI"` earns the moment the name is read as
    /// bases. A four-letter name made only of IUPAC codes would not even error.
    #[test]
    fn a_library_search_takes_an_enzyme_by_name_and_never_as_bases() {
        let dir = library(&[
            (
                "bsa.fa",
                &fa(
                    "bsa",
                    &format!("{}GGTCTC{}", "A".repeat(30), "A".repeat(30)),
                ),
            ),
            ("none.fa", &fa("clean", &"ACGTTT".repeat(11))),
        ]);
        let text = call_tool(
            "search_library",
            vec![("folder", s(dir.clone())), ("enzyme", s("BsaI"))],
        );
        assert!(text.contains("1 record(s) matched"), "{text}");
        assert!(text.contains("bsa"), "{text}");

        // A name that is not in the table is refused with the size of the
        // table, never searched for as the literal bases B-s-a-I.
        let (text, failed) = call_tool_full(
            "search_library",
            vec![("folder", s(dir.clone())), ("enzyme", s("NotAnEnzyme"))],
        );
        assert!(failed, "{text}");
        assert!(text.contains("not in the shipped table"), "{text}");

        // And the two ways of asking are not a pair.
        let (text, failed) = call_tool_full(
            "search_library",
            vec![
                ("folder", s(dir)),
                ("enzyme", s("BsaI")),
                ("motif", s("GAATTC")),
            ],
        );
        assert!(failed, "{text}");
        assert!(text.contains("two different questions"), "{text}");
    }

    /// PROVEN TO FAIL: with `Some(v) => Ok(Some(v as u64))` and no sign check —
    /// `min_length -1 was read as a bound: ... no records matched`, because
    /// `-1 as u64` is 18446744073709551615 and no record is that long, so an
    /// obvious typo came back as a clean negative answer.
    #[test]
    fn a_negative_bound_is_refused_rather_than_wrapped() {
        let dir = library(&[("pUC.fa", &fa("pUC", &"ACGTTT".repeat(11)))]);
        let (text, failed) = call_tool_full(
            "search_library",
            vec![
                ("folder", s(dir)),
                ("name", s("pUC")),
                ("min_length", Value::Number(-1.0)),
            ],
        );
        assert!(failed, "min_length -1 was read as a bound: {text}");
        assert!(text.contains("not a negative"), "{text}");
    }

    /// PROVEN TO FAIL: with the argument dropped — `a bound of 0 still walked
    /// the subdirectory: 2 record(s) in 2 file(s); no index to read, so every
    /// file was read -- 2 record(s) matched   deep/buried.fa#1  buried  66 bp
    /// undeclared   top.fa#1  top  66 bp undeclared`, which is what a run with
    /// no bound at all prints.
    ///
    /// The bug `pl find --max-depth` carried and `scan_options` documents: an
    /// option read and then not used leaves a run character-for-character
    /// identical to one that never passed it, so nothing in the output can be
    /// checked against what was asked for. Depth 0 is the cheapest value to
    /// prove it with, because it is the one no default could be mistaken for.
    #[test]
    fn a_depth_bound_of_zero_reads_the_folder_and_names_what_it_did_not_enter() {
        let dir = library(&[
            ("top.fa", &fa("top", &"ACGTTT".repeat(11))),
            ("deep/buried.fa", &fa("buried", &"TTGCAA".repeat(11))),
        ]);
        let text = call_tool(
            "search_library",
            vec![
                ("folder", s(dir.clone())),
                ("name", s("p")),
                ("max_depth", Value::Number(0.0)),
            ],
        );
        // The folder's own files are read...
        assert!(
            text.contains("top.fa"),
            "max_depth was accepted and not applied: {text}"
        );
        // ...the subdirectory is not...
        assert!(
            !text.contains("buried"),
            "a bound of 0 still walked the subdirectory: {text}"
        );
        // ...and the reply says which, rather than leaving a partial answer
        // looking like a whole one.
        assert!(text.contains("scan incomplete"), "{text}");
        assert!(text.contains("deep"), "{text}");

        // A negative depth is not a bound; `whole_arg` keeps it a number and the
        // range check refuses it rather than casting it to a huge `usize`.
        let (text, failed) = call_tool_full(
            "search_library",
            vec![
                ("folder", s(dir)),
                ("name", s("p")),
                ("max_depth", Value::Number(-1.0)),
            ],
        );
        assert!(failed, "max_depth -1 was accepted: {text}");
        assert!(text.contains("expected 0 to 1024"), "{text}");
    }

    /// PROVEN TO FAIL: with the `is_dir` check removed — `a file was accepted
    /// as a folder: 0 record(s) in 0 file(s); no index to read, so every file
    /// was read   scan incomplete: <path>: Not a directory (os error 20)
    /// records under the part that was not walked are missing from everything
    /// below   1 file(s) could not be read:     <path>: Not a directory (os
    /// error 20) -- no records matched`, at `isError: false`.
    ///
    /// Measured, and not what was guessed here first: the walk does not climb
    /// to the file's parent and answer about its neighbours. What it does is
    /// worse in a quieter way — it returns a well-formed *search result*,
    /// `no records matched`, for a path that was never searchable, with the
    /// real reason reported twice over as a file it could not read. A caller
    /// that passed a file by mistake gets an answer rather than a correction.
    #[test]
    fn a_file_given_where_a_folder_belongs_is_refused() {
        let path = fixture("one.fa", &fa("pUC", &"ACGTTT".repeat(11)));
        let (text, failed) = call_tool_full(
            "search_library",
            vec![("folder", s(path)), ("name", s("pUC"))],
        );
        assert!(failed, "a file was accepted as a folder: {text}");
        assert!(text.contains("not a folder"), "{text}");
    }
}
