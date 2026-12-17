//! `pl` — inspect, convert and digest sequence files.
//!
//! Everything is local. No account, no telemetry, and nothing is ever sent
//! about a molecule you opened.
//!
//! **One verb is not local, and saying so here is the point.** `pl update`
//! makes an HTTPS request to the release page, and it is the only code path in
//! this binary that can: the whole network surface is `cmd_update`, which runs
//! only when `update` is the verb in argv. Every other verb in this file could
//! not reach a socket if it wanted to. That is not an inference from reading —
//! `tests/cli.rs`'s `only_the_update_verb_can_reach_the_network` reads this
//! source and fails if a call into `pl_update` appears anywhere else.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

// `load` is deliberately absent: it drops the `LoadReport` by construction, and
// every verb here that used it answered about record 1 of a multi-record file
// with nothing to say so. Import `load_with_report` and report, or refuse.
use pl_fileio::{detect, fasta, genbank, load_with_report, snapgene, Format};

const USAGE: &str = "\
pl -- Polylinker command line

USAGE:
    pl info    <file>...                 summarise each file
    pl convert <file>... [options]       convert to GenBank or FASTA
    pl digest  <file> [--enzyme NAME]    restriction sites
               [--unique]                what cuts this once
               [--absent-from <file>]    and not that one
    pl blocks  <file.dna>                anatomy of a SnapGene container
    pl checksum <file>...                SEGUID v2 checksums
    pl export  <file>... [options]       plasmid map as SVG, PDF, EPS or PNG
    pl find-motif <IUPAC> <file>         search a sequence, both strands
    pl tm      <OLIGO>...                melting temperature
    pl goldengate <OVERHANG>...          check a Type IIS overhang set
    pl ends    <ENZYME>...               which cut ends can be ligated together
    pl primers <file> --primer SEQ       where primers anneal
    pl design  <file> --region A..B      pick a PCR primer pair for a region
    pl trace   <file.ab1>... [--svg F]   read or draw a Sanger chromatogram
    pl orfs    <file> [--table N]        open reading frames, six frames
    pl sanger  <read>... --ref <file>    did the clone work?
    pl diff    <reference> <query>       what changed between two molecules
    pl mutate  <file> --residue N        how to make a protein change
               --to A | --silent         the residue wanted, or a recoding
    pl annotate <file>...                find known features in a plasmid
    pl seqstat <file>... [--protein]     composition, and what the CDSs weigh
               [--codon] [--repeats]     codon usage; repeats and homopolymers
               [--initiation]            what context each CDS starts in
               [--cpg] [--terminators]   CpG islands; where transcription may stop
    pl gel     <file> --cut A --cut B    will the digest be readable?
    pl methods [topic]                   what to write in your methods section
    pl licences                          who the annotation data and fonts belong to
    pl update  [--check]                 ask the release page for a newer version
                                         — the one verb here that uses a network

    pl index   <dir>... [options]        build or refresh a folder's index
    pl find    <dir> [filters]           search it (--motif/--enzyme/--text/...)
    pl library <dir> [options]           what is indexed, and what could not be

CONVERT OPTIONS:
    --to <genbank|fasta|dna>     output format (default: genbank)
    -o, --outdir <dir>           where to write (default: beside the input)
    --stdout                     write to stdout instead of files

INDEX OPTIONS:
    --verify                     re-read the files that stored a hash and check
                                 it; a file too large to hash carries none, and
                                 is named as unchecked rather than passed
    --rebuild                    ignore any existing index
    --index-at <dir>             keep the index here instead of the OS cache
    --follow-links               follow symbolic links (off by default)
    --max-depth <n>              default 32

GEL OPTIONS:
    --cut <ENZYME>               add to the digest; repeat for a double digest
    --lane <A+B>                 a whole lane, enzymes joined by '+'
    --agarose <percent>          default 1.0
    --ladder <1kb|100bp|1kb-plus>  default 1kb
    --band-mm <mm>               how wide a band is (default 1.5) — this is
                                 what decides whether two fragments resolve
    --run-mm <mm>                how far the dye front ran (default 80)
    --svg <file>                 draw it

ANNOTATE OPTIONS:
    --include-proposed           search rows no human has signed off on
    --min-identity <0..1>        default 0.96
    --min-coverage <0..1>        default 0.30
    --code <transl_table>        genetic code, default 11 (bacterial). Decides
                                 which codons may open a reading frame, and so
                                 whether a peptide tag counts as fused to one:
                                 table 1 does not accept GTG, which five of the
                                 shipped markers begin with
    --no-protein                 skip six-frame protein matching
    --fragments                  list partial hits too
    --genbank                    write an annotated GenBank record to stdout
    --db                         describe the shipped database and exit

TRACE OPTIONS:
    --svg <file>                 draw the chromatogram
    --bases <FIRST..LAST>        which called bases to draw (default all)
    --width <points>             drawing width (default 1200)
    --accessible                 Okabe-Ito colours, not the red/green classic

SANGER OPTIONS:
    --ref <file>                 the reference to compare against
    --ref-seq <ACGT>             a reference sequence instead of a file
    --read <ACGT>                a read instead of a trace file
    --min-quality <n>            Phred at or above which to believe a
                                 difference (default 20)
    --all                        list low-confidence differences too

ORFS OPTIONS:
    --table <n>                  NCBI genetic code (default 11, bacterial)
    --min-aa <n>                 shortest ORF to report (default 30)
    --any-start                  stop-to-stop runs, not just real start codons
    --complete-only              drop frames that run off the end
    --seq <ACGT>                 a sequence instead of a file
    --circular                   with --seq, treat it as a circle
    --translate                  print the protein
    --tables                     list every genetic code and exit

FIND OPTIONS:
    --motif <IUPAC>              both strands, origin-aware
    --enzyme <NAME>              the site of a shipped enzyme
    --name <S>                   substring of the path or molecule name
    --text <S>                   substring of features, primers and notes
    --absent                     invert the sequence criteria only
    --topology <circular|linear|undeclared>
    --state <ok|no-bases|annotation-track|...>
    --length <MIN..MAX>          bases
    --features <MIN..MAX>
    --limit <N>                  default 200
    --no-index                   answer from the files, ignoring the index

LIBRARY OPTIONS:
    --problems                   every record that could not be fully read

DESIGN OPTIONS:
    --region <A..B>              the target, 1-based inclusive. Required.
                                 On a circle A > B means the region crosses the
                                 origin, which is ordinary on a plasmid.
    --seq <BASES>                template, instead of a file
    --circular                   with --seq
    --mode <contain|within>      contain: the product contains all of A..B and a
                                 primer may begin outside it (cloning an ORF).
                                 within: both primers lie inside A..B (a qPCR
                                 amplicon inside a gene). Default contain.
    --flank <N>                  how far outside A..B a primer's OUTER end may
                                 sit, contain only. Default 200. --flank 0 pins
                                 the two outer ends exactly to A and B, which is
                                 what seamless cloning wants -- and is also the
                                 setting most likely to return nothing, because
                                 it leaves only one 5' end and 10 lengths per
                                 side. Measured on 35 plasmids: 12 designed, 23
                                 refused. Raise it a few bases before relaxing
                                 anything physical.
    --rt                         RT-PCR preset. Prints the bacteria caveat: this
                                 CANNOT exclude genomic DNA, because bacterial
                                 genes have no introns to span.
    --len <MIN..MAX>             primer length, default 18..27
    --len-opt <N>                default 20
    --tm <MIN..MAX>              footprint Tm, default 52..58 -- ON THIS MODEL'S
                                 50 mM Na+ SCALE, where an ordinary PCR buffer
                                 sits about 5 C higher. Pass --na 150 to design
                                 on the bench scale instead.
    --tm-opt <C>                 default 55
    --tm-diff <C>                max |Tm_f - Tm_r|, default 5
    --gc <MIN..MAX>              default 40..60, REPORTED and not a gate
    --gc-hard                    make it a gate. Measured, on a 22% GC template
                                 it cuts the forward survivors from 17 to 1 --
                                 one candidate from an empty result, on a
                                 criterion the Tm window already covers. That
                                 is why it is off.
    --gc-clamp <MIN..MAX>        G or C among the LAST 5 bases, default 1..3
    --max-poly <N>               longest run of one base, default 4 (G: 3)
    --product <MIN..MAX>         amplicon length, default 100..3000. The
                                 AMPLICON's, so any 5' tails count toward it --
                                 that is the molecule that runs on the gel.
    --product-opt <N>            penalise distance from this, on a log scale
    --max <N>                    pairs to report, default 5
    --add-5 <ENZYME>             add this enzyme's site as a 5' tail, forward
    --add-3 <ENZYME>             ... reverse
    --spacer <BASES>             bases 5' of the added site. None by default; a
                                 warning says why you may want some. Needs
                                 --add-5 or --add-3: with no added site there is
                                 nothing for a spacer to sit 5' of
    --vector <file>              count the added enzymes' sites in a vector too,
                                 with Dam/Dcm methylation applied: a blocked
                                 site is not a usable single cutter. Needs
                                 --add-5 or --add-3 -- those are the sites that
                                 get counted -- and the file must hold one record
    --vector-circular            read the vector as a plasmid. FASTA carries no
                                 topology, and a site straddling the origin of a
                                 vector read as linear is reported as absent
    --dam- / --dcm-              the vector prep is dam- / dcm-. Both are
                                 assumed PRESENT, which is an ordinary lab strain
    --cpg                        the vector is CpG methylated (a mammalian cell
                                 line, or M.SssI). Off by default
                                 (--vector-circular, --dam-, --dcm- and --cpg all
                                 describe a vector, so each needs --vector)
    --off-seed <N>               3'-anchored seed for the off-target scan, 8-32,
                                 default 12. Raising it makes the scan faster
                                 and BLINDER: 12 is pl-clone's own MIN_ANNEAL,
                                 so above it this tool would offer pairs its own
                                 simulator refuses as not specific
    --no-specificity             skip the off-target scan, and say so
    --table <1998|2004>          } spelled exactly as `pl tm` spells them
    --na <mM>                    }
    --oligo <nM>                 }
    --salt <santalucia|schildkraut|none>

PRIMERS OPTIONS:
    --primer <SEQ>               a primer, repeatable
    --seq <BASES>                template, instead of a file
    --circular                   with --seq
    --seed <N>                   3'-anchored seed length, 8-35 (default 14)
    --seed-mismatch              allow one, never at the 3' end
    --exact                      footprint stops at the first mismatch
                                 (pydna and SnapGene behave this way)

GOLDENGATE OPTIONS:
    --enzyme <NAME>              digest a file with a Type IIS enzyme instead

TM OPTIONS:
    --table <1998|2004>          SantaLucia parameter set (default: 1998)
    --na <mM>                    monovalent cation (default: 50)
    --oligo <nM>                 strand concentration (default: 50)
    --salt <santalucia|schildkraut|none>

FIND-MOTIF OPTIONS:
    --seq <BASES>                search this literal sequence instead of a file
    --topology <circular|linear> overrides the file's own topology; with --seq,
                                 which carries none, the default is linear

EXPORT OPTIONS:
    --width <px>                 canvas width  (default: 720)
    --height <px>                canvas height (default: 720)
    --sites <unique|dual|all|none>
                                 which restriction sites to label (default:
                                 unique -- the same rule the desktop map
                                 applies, so the two agree)
    --pdf                        write PDF instead of SVG
    --eps                        write EPS instead of SVG
    --png                        write PNG instead of SVG
    --dpi <n>                    PNG resolution, 72 to 2400 (default: 300).
                                 Refused, not clamped, and refused without
                                 --png: the other three formats are vector and
                                 have no resolution to set
    --mm <width>                 final printed width in millimetres
    --journal <name>             column width and type floor from a preset
    --column <single|double>     which of the preset's two column widths
                                 (default single). Needs --journal, since the
                                 widths come from the preset, and cannot be
                                 combined with --mm, which sets the width itself
    --check-contrast             measure every colour against WCAG 2.2 AA, on
                                 the white ground the figure itself carries
    --no-ruler                   omit the base-position ruler
    -o, --outdir <dir>           where to write (default: beside the input)
    --stdout                     write to stdout instead of files

DIGEST OPTIONS:
    --enzyme <NAME>              restrict to one enzyme (repeatable)
    --unique                     only enzymes that cut exactly once
    --non-cutters                only enzymes that do not cut

UPDATE OPTIONS:
    --check                      say whether a newer release exists, and stop.
                                 One request, for a few hundred bytes of text
    --to <dir>                   where to put the verified download (default:
                                 the current directory). The directory pl is
                                 installed in is refused, not used

    WHAT THIS SENDS, because you are entitled to know before you run it. `pl
    update` is the only part of Polylinker that opens a network connection, and
    it does so only in the run that names this verb. It sends no sequence, no
    file name, no identifier and no version number: an HTTPS GET to github.com
    for the release manifest, which tells that server your IP address and that
    somebody asked. Nothing else in this program can reach the network at all.

    Without --check it also downloads the release, and keeps it only if the
    manifest is signed by the release key compiled into this binary — a checksum
    from the same server would prove nothing about whoever is serving it. It
    then prints the path and stops. It installs nothing and replaces nothing;
    running the file is yours to do, and to watch.

GLOBAL:
    --json                       machine-readable output. Taken by info, digest,
                                 find-motif, find, library, tm, goldengate,
                                 sanger, diff, mutate, orfs, primers, design,
                                 trace and seqstat; every other verb refuses it
                                 as an unknown option

Formats are detected from content, never from the file extension.
";

/// Escape a string for JSON. Hand-written to keep the dependency list readable.
fn json_str(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() || args[0] == "-h" || args[0] == "--help" {
        print!("{USAGE}");
        return ExitCode::SUCCESS;
    }
    let (cmd, rest) = args.split_first().unwrap();
    // `--help` after the verb, not just before it. Every verb now rejects an
    // option it does not know (see `parse_args`), and `pl convert --help` is a
    // habit, not a typo -- answering it with "unknown option" would be a worse
    // reply than the silent shrug it replaced.
    if rest.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return ExitCode::SUCCESS;
    }
    let result = match cmd.as_str() {
        "info" => cmd_info(rest),
        "convert" => cmd_convert(rest),
        "digest" => cmd_digest(rest),
        "blocks" => cmd_blocks(rest),
        "checksum" => cmd_checksum(rest),
        "export" => cmd_export(rest),
        "find-motif" => cmd_find_motif(rest),
        "tm" => cmd_tm(rest),
        "goldengate" => cmd_goldengate(rest),
        "ends" => cmd_ends(rest),
        "primers" => cmd_primers(rest),
        "design" => cmd_design(rest),
        "orfs" => cmd_orfs(rest),
        "sanger" => cmd_sanger(rest),
        "diff" => cmd_diff(rest),
        "mutate" => cmd_mutate(rest),
        "annotate" => cmd_annotate(rest),
        "seqstat" => cmd_seqstat(rest),
        "gel" => cmd_gel(rest),
        "methods" => cmd_methods(rest),
        "licences" | "licenses" => cmd_licences(rest),
        "trace" => cmd_trace(rest),
        "index" => cmd_index(rest),
        "find" => cmd_find(rest),
        "library" => cmd_library(rest),
        "bench-adapter" => cmd_bench_adapter(rest),
        "cut-adapter" => cmd_cut_adapter(rest),
        "update" => cmd_update(rest),
        "-V" | "--version" => {
            // The commit, not just the version. There is still no auto-updater
            // by design (docs/RELEASING.md): `pl update --check` exists, but it
            // runs when it is typed and never otherwise, so this line remains
            // the only thing that answers "which build is this" without a
            // network — and every build between two releases says 0.1.1.
            // `build.rs` stamps it, and marks it `-dirty` when the tree it was
            // built from had uncommitted changes, because then the commit does
            // not describe this binary.
            //
            // It is also the more trustworthy of the two answers. `pl update
            // --check` compares this constant against a claim by whatever is
            // answering on that hostname; this prints what was compiled in.
            println!("pl {} ({})", env!("CARGO_PKG_VERSION"), env!("PL_COMMIT"));
            Ok(())
        }
        other => Err(format!("unknown command '{other}'\n\n{USAGE}")),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("pl: {e}");
            ExitCode::FAILURE
        }
    }
}

/// Split arguments into positional files and flags.
struct Args {
    files: Vec<PathBuf>,
    flags: Vec<(String, Option<String>)>,
}

/// Split arguments into positional files and flags.
///
/// `valued` names the options that consume the next argv token, `boolean` the
/// rest; together they are the verb's whole vocabulary, and anything else is a
/// hard error.
///
/// It used to accept any `-`/`--` token with no allowed-name list, and no verb
/// ever looked at `Args.flags` for names it did not recognise, so a mistyped
/// option was dropped and the command answered with its defaults. `pl orfs
/// plasmid.gb --min-a 50` made `min-a` a flag nobody reads and pushed `"50"`
/// onto `files`, where `a.files.first()` discarded it: `min_aa` stayed at the
/// default 30 and every 30-49 aa ORF the user had just asked to exclude was
/// printed, exit 0. `pl digest x.gb --uniqe` listed every cut site instead of
/// the unique cutters, leaving no stray positional to notice. A typo that
/// changes the answer must not be indistinguishable from the answer.
fn parse_args(args: &[String], valued: &[&str], boolean: &[&str]) -> Result<Args, String> {
    let mut files = Vec::new();
    let mut flags = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        if let Some(name) = a.strip_prefix("--").or_else(|| a.strip_prefix('-')) {
            let (name, inline) = match name.split_once('=') {
                Some((n, v)) => (n, Some(v.to_string())),
                None => (name, None),
            };
            if !valued.contains(&name) && !boolean.contains(&name) {
                let mut known: Vec<String> = valued
                    .iter()
                    .chain(boolean.iter())
                    .map(|n| format!("--{n}"))
                    .collect();
                known.sort();
                return Err(format!(
                    "unknown option '{a}'; this command takes {}",
                    if known.is_empty() {
                        "no options".to_string()
                    } else {
                        known.join(", ")
                    }
                ));
            }
            let value = if inline.is_some() {
                inline
            } else if valued.contains(&name) {
                i += 1;
                Some(
                    args.get(i)
                        .cloned()
                        .ok_or_else(|| format!("--{name} needs a value"))?,
                )
            } else {
                None
            };
            flags.push((name.to_string(), value));
        } else {
            files.push(PathBuf::from(a));
        }
        i += 1;
    }
    Ok(Args { files, flags })
}

impl Args {
    fn has(&self, name: &str) -> bool {
        self.flags.iter().any(|(k, _)| k == name)
    }
    fn get(&self, name: &str) -> Option<&str> {
        self.flags
            .iter()
            .find(|(k, _)| k == name)
            .and_then(|(_, v)| v.as_deref())
    }
    fn get_all(&self, name: &str) -> Vec<&str> {
        self.flags
            .iter()
            .filter(|(k, _)| k == name)
            .filter_map(|(_, v)| v.as_deref())
            .collect()
    }
    fn require_files(&self) -> Result<(), String> {
        if self.files.is_empty() {
            Err("no input files".into())
        } else {
            Ok(())
        }
    }
}

fn read(path: &Path) -> Result<Vec<u8>, String> {
    std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))
}

/// Do these two paths name the same file on disk?
///
/// Compared after canonicalisation, so `./x.gb` and `x.gb` are recognised as
/// one file. `canonicalize` requires the path to exist, which is true of the
/// input and false of a destination that has not been written yet — so the
/// destination falls back to canonicalising its parent directory and comparing
/// the file name.
/// Pick a destination that does not overwrite an input or an earlier output.
///
/// `pl convert` and `pl export` have always de-collided their outputs and
/// refused to write over an input. `pl trace --svg` and `pl gel --svg` grew the
/// same multi-input handling without either guard, so two inputs sharing a file
/// stem produced two "-> X.svg" success lines and one file: the first
/// molecule's picture was overwritten and the CLI reported success for both.
/// Reproduced with two distinct fixtures before this existed.
///
/// The suffix scheme matches `cmd_convert`, so the behaviour is one thing to
/// learn rather than three.
fn claim_output(
    desired: PathBuf,
    input: &Path,
    claimed: &mut Vec<PathBuf>,
    renamed: &mut usize,
) -> Result<PathBuf, String> {
    if same_file(input, &desired) {
        return Err(format!(
            "{}: writing here would overwrite the input file. Choose another --svg path.",
            desired.display()
        ));
    }
    if !claimed.contains(&desired) {
        claimed.push(desired.clone());
        return Ok(desired);
    }
    let stem = desired
        .file_stem()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_else(|| "out".into());
    let ext = desired
        .extension()
        .map(|e| e.to_string_lossy().to_string())
        .unwrap_or_else(|| "svg".into());
    let mut n = 2;
    loop {
        let candidate = desired.with_file_name(format!("{stem}-{n}.{ext}"));
        if !claimed.contains(&candidate) && !same_file(input, &candidate) {
            *renamed += 1;
            claimed.push(candidate.clone());
            return Ok(candidate);
        }
        n += 1;
    }
}

fn same_file(a: &Path, b: &Path) -> bool {
    if a == b {
        return true;
    }
    let real = |p: &Path| -> Option<PathBuf> {
        match std::fs::canonicalize(p) {
            Ok(c) => Some(c),
            Err(_) => {
                let dir = std::fs::canonicalize(p.parent().filter(|d| !d.as_os_str().is_empty())?)
                    .ok()?;
                Some(dir.join(p.file_name()?))
            }
        }
    };
    match (real(a), real(b)) {
        (Some(x), Some(y)) => x == y,
        // If either side cannot be resolved, fall back to the literal
        // comparison already made above rather than guessing.
        _ => false,
    }
}

/// Say so when a file held more records than the verb looked at.
///
/// `load` returns record 1 and every verb below then analyses it as though it
/// were the file. Nine of them bound the `LoadReport` to `_`, so `pl digest
/// multi.gbk --json` emitted `{"file":…, "bp":…, "circular":…, "digests":[…]}`
/// and the text path asserted "N unique cutter(s)" — statements true of one
/// record, presented as facts about the file, with no record count and no
/// warning. 8 of 303 GenBank files and 351 FASTA files in this project's corpus
/// hold more than one record, and `pl-fileio`'s own worked example is a
/// 124-record `.gbk`. `convert` and `export` refuse outright; these verbs
/// answer about record 1, which is defensible only if they say so.
///
/// stderr, not stdout, so a `--json` consumer still gets one parseable document
/// and the warning is not swallowed by a redirect of the answer.
fn note_first_record_only(label: &str, report: &pl_fileio::LoadReport, what: &str) {
    if report.truncated() {
        eprintln!(
            "pl: {label}: {} records in this file; only the first was {what}",
            report.records
        );
    }
}

/// Say when the molecule contradicts itself, before answering questions about it.
///
/// `Molecule::validate()` was reached from exactly one place in the whole
/// workspace — `pl-gui`'s document loader — so every check it performs was
/// invisible to anyone using the terminal. The reachable case is dull and
/// common: a GenBank record whose `//` terminator is missing and which has
/// something after the sequence. The ORIGIN loop reads on to end of file, so a
/// 12 bp record with a mail-client footer loads as
/// `acgtacgtacgt--SentfrommyiPhone`, 30 bases, against a LOCUS line that says
/// 12. Nothing was suspect, no location was unrepresentable, and `pl info`
/// printed `30 bp` beside `declared_bp 12` without ever remarking that a file
/// disagreeing with itself is a file to look at.
///
/// A notice, not a refusal: the bases may well be the ones the user wants, and
/// `pl convert` writing a 30 bp record is a defensible thing to do as long as
/// it says the header claimed 12. stderr for the same reason as
/// `note_first_record_only` — a `--json` consumer keeps one parseable document.
fn note_self_contradiction(label: &str, mol: &pl_core::Molecule) {
    for problem in mol.validate() {
        eprintln!("pl: {label}: {problem}");
    }
}

/// Refuse to answer about a molecule that carries no bases.
///
/// `pl digest` has always done this ("no bases to digest") and `pl design`
/// refuses both no-bases classes in `pl-design`'s own words. Six other verbs
/// answered instead. On `anno.gb` — a GenBank record whose LOCUS line declares
/// 4000 bp and whose ORIGIN is empty, which `pl info` correctly describes as
/// "4000 bp DECLARED, but this file carries no bases" — `pl gel --cut EcoRI`
/// printed "none of these enzymes cuts this molecule", `pl orfs` "no ORF of 30
/// aa or more", `pl primers` "no binding site", `pl annotate` "nothing found",
/// `pl find-motif` "no hits" and `pl goldengate --enzyme BsaI` "no structural
/// fault found": six negative verdicts computed from zero bases, every one at
/// exit 0, and every one printing `0 bp` for a record that declares 4000.
/// `pl find` over the same file already says "0 of 1 records searched — 1 have
/// no sequence (a declared length, no bases)"; these verbs are the
/// single-molecule form of that question and have to be as honest.
///
/// The predicate is `seq.is_empty()`, the one `cmd_digest` uses — **not**
/// `is_annotation_track()`, which requires `declared_len` to be 0 and is
/// therefore false for exactly the commonest case, a GenBank record that
/// declares a length and ships none of it.
fn refuse_without_bases(label: &str, mol: &pl_core::Molecule, what: &str) -> Result<(), String> {
    if !mol.seq.is_empty() {
        return Ok(());
    }
    let declared = mol.declared_len.unwrap_or(0);
    if declared > 0 {
        return Err(format!(
            "{label}: this file declares {declared} bases and carries none of them -- \
             annotation-only GenBank. There is nothing here to {what}."
        ));
    }
    if !mol.features.is_empty() {
        return Err(format!(
            "{label}: this is an annotation track: it carries {} feature{} and no bases, so \
             there is nothing here to {what}. Open the sequence these coordinates describe.",
            mol.features.len(),
            if mol.features.len() == 1 { "" } else { "s" }
        ));
    }
    Err(format!(
        "{label}: this record carries no bases, so there is nothing here to {what}."
    ))
}

/// Say what the record just written could not carry, from both directions.
///
/// Four channels, and `pl convert` learned each of them separately: what the
/// *writer* could not carry (the `_reporting` variants fill a `Vec<String>` that
/// the plain wrappers throw away), what the *reader* could not build out of the
/// source's notes block or its exotic locations, and which features have no
/// GenBank-expressible strand and go out as forward. `pl annotate --genbank`
/// writes the same record with the same writer to the same stream and said none
/// of the four: a `misc_feature join(1..10,J00194.1:200..300)` came out as
/// `misc_feature 1..10` — 10 bp where the source claimed 111 — and a
/// `gap(unk100)` feature vanished outright, with empty stderr and exit 0.
/// Factored here so a fourth writer cannot forget them one at a time.
///
/// `written` is the molecule actually encoded, not the one loaded: `pl annotate`
/// adds features before writing, and the orientation question is about what
/// went into the file.
fn note_output_losses(
    label: &str,
    format_name: &str,
    absent: &[String],
    reduced: &[String],
    report: &pl_fileio::LoadReport,
    written: &pl_core::Molecule,
    is_genbank: bool,
) {
    if !absent.is_empty() {
        eprintln!(
            "pl: {label}: {} item(s) the {format_name} writer could not carry: {}",
            absent.len(),
            absent
                .iter()
                .take(3)
                .cloned()
                .collect::<Vec<_>>()
                .join("; ")
        );
    }
    // A SEPARATE SENTENCE, because it is a different claim and a reader who
    // skims will act on the verb. "Could not carry" above means open the file
    // and the annotation is gone; this means open the file, find the
    // annotation, and something about it is smaller than it was. Folding the
    // two into one line would make the milder one sound like the graver one
    // and — worse, since this is the direction people actually get hurt — the
    // graver one sound like the milder.
    //
    // The terminal is the surface that can afford two sentences. The browser
    // build has one output buffer, which is why `crates/pl-wasm` refuses
    // outright on the first list and annotates the download with the second,
    // and why for a few hours on 2026-09-03 — when both went down one channel
    // — it refused to export any molecule whose primer carried a note.
    if !reduced.is_empty() {
        eprintln!(
            "pl: {label}: {} item(s) the {format_name} writer could only write in a reduced \
             form: {}",
            reduced.len(),
            reduced
                .iter()
                .take(3)
                .cloned()
                .collect::<Vec<_>>()
                .join("; ")
        );
    }
    // The *reader's* half of the same sentence, and it has to be said by the
    // verb that writes the lossy copy rather than only by `pl info`. A `.dna`
    // whose block 6 holds `<References><Reference pubMedID=".." title=".."/>`
    // — a published citation, on 3 of the 33 real files this was checked
    // against — went through with exit 0, an empty stderr, and
    // `<References></References>` in the output. Re-reading that output reports
    // nothing, because by then there is nothing left to report: one hop and the
    // loss is both total and invisible.
    //
    // Not folded into the line above: that one says "the writer could not
    // carry", this says "the file held something the reader could not build".
    // Ungated by format — GenBank and FASTA discard the notes block wholesale,
    // so the statement is no less true there.
    if !report.unrepresentable_notes.is_empty() {
        eprintln!(
            "pl: {label}: {} part(s) of the source's notes block this model cannot hold, so \
             the output does not carry them: {}",
            report.unrepresentable_notes.len(),
            report
                .unrepresentable_notes
                .iter()
                .take(3)
                .cloned()
                .collect::<Vec<_>>()
                .join(", ")
        );
    }
    if !report.unrepresentable_locations.is_empty() {
        eprintln!(
            "pl: {label}: {} location(s) the reader could not represent, so the output does \
             not carry them: {}",
            report.unrepresentable_locations.len(),
            report
                .unrepresentable_locations
                .iter()
                .take(3)
                .cloned()
                .collect::<Vec<_>>()
                .join(", ")
        );
    }
    // A different statement, and GenBank-only: GenBank cannot express an
    // unoriented or bidirectional feature, so those are written as forward. Say
    // so rather than letting the export publish a directional claim the source
    // never made.
    if is_genbank {
        let lossy = written.features_without_expressible_orientation();
        if !lossy.is_empty() {
            eprintln!(
                "pl: {label}: {} feature(s) have no GenBank-expressible strand and are written as forward: {}",
                lossy.len(),
                lossy
                    .iter()
                    .take(3)
                    .map(|(_, f)| f.name.as_str())
                    .collect::<Vec<_>>()
                    .join(", ")
            );
        }
    }
}

/// Which input, if any, this destination would land on top of.
///
/// The whole input list, not just the file being converted right now: `pl
/// convert seqA.fa seqA.gb --to genbank` derives `seqA.gb` from `seqA.fa`, and
/// the file it would clobber is one the run has not opened yet.
fn collides_with_input(dest: &Path, inputs: &[PathBuf]) -> Option<PathBuf> {
    inputs.iter().find(|i| same_file(i, dest)).cloned()
}

/// Where a per-input output goes: `--outdir` if given, beside the input if not.
fn destination_dir(input: &Path, outdir: &Option<PathBuf>) -> PathBuf {
    outdir.clone().unwrap_or_else(|| {
        input
            .parent()
            .map(Path::to_path_buf)
            .unwrap_or_else(|| PathBuf::from("."))
    })
}

fn title_of(path: &Path) -> String {
    path.file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| "sequence".into())
}

// ---------------------------------------------------------------------------

fn cmd_info(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &[], &["json"])?;
    a.require_files()?;

    if a.has("json") {
        // Accumulate, then print once.
        //
        // `println!("[")` ran before `read(path)?`, so an unreadable file
        // aborted mid-document: `pl info --json missing.fa ok.fa ok2.fa` emitted
        // exactly "[" plus a newline, processed neither valid file, and left a
        // unparseable array behind. A *parse* failure was already reported
        // per-file; only an I/O failure had this behaviour. `cmd_checksum
        // --stdin-json` already accumulates, which makes truncation structurally
        // impossible — this is that pattern.
        let mut out = String::from("[\n");
        let mut first = true;
        let mut failed = false;
        for path in &a.files {
            if !first {
                out.push_str(",\n");
            }
            first = false;
            let data = match read(path) {
                Ok(d) => d,
                Err(e) => {
                    // Same shape as a parse failure, so a consumer has one
                    // error form to handle rather than two.
                    failed = true;
                    out.push_str(&format!(
                        "  {{{}: {}, {}: {}}}",
                        json_str("file"),
                        json_str(&path.display().to_string()),
                        json_str("error"),
                        json_str(&e)
                    ));
                    continue;
                }
            };
            match load_with_report(&data) {
                Err(e) => out.push_str(&format!(
                    "  {{{}: {}, {}: {}}}",
                    json_str("file"),
                    json_str(&path.display().to_string()),
                    json_str("error"),
                    json_str(&e.to_string())
                )),
                Ok((mol, fmt, report)) => {
                    note_self_contradiction(&path.display().to_string(), &mol);
                    let sites: usize = mol.primers.iter().map(|p| p.sites.len()).sum();
                    let lower = mol.seq.iter().filter(|b| b.is_ascii_lowercase()).count();
                    // Notes, with their attributes. This is the only machine-
                    // readable view of block 6 the CLI has, and it exists so
                    // `reference/python/tests/xcheck_rust.py` can compare it:
                    // two independently written parsers had silently disagreed
                    // about that block for as long as both existed — Python kept
                    // `<Empty/>` and Rust dropped it, Python collapsed a
                    // repeated tag and Rust kept both — because the cross-check
                    // compared bases, features and primer counts and nothing
                    // else. An `.dna` attribute is exactly the kind of detail
                    // one implementation notices and the other does not.
                    let notes: Vec<String> = mol
                        .notes
                        .iter()
                        .map(|n| {
                            let attrs: Vec<String> = n
                                .attrs
                                .iter()
                                .map(|(k, v)| {
                                    format!(
                                        "{{{}: {}, {}: {}}}",
                                        json_str("name"),
                                        json_str(k),
                                        json_str("value"),
                                        json_str(v)
                                    )
                                })
                                .collect();
                            format!(
                                "{{{}: {}, {}: {}, {}: [{}]}}",
                                json_str("name"),
                                json_str(&n.key),
                                json_str("value"),
                                json_str(&n.value),
                                json_str("attrs"),
                                attrs.join(", ")
                            )
                        })
                        .collect();
                    // `Feature::start`/`end` are a min and a max over the
                    // segments, and this is the format that suffers most for
                    // it. `genbank::write` emits an origin-crossing feature as
                    // `join(2677..2686,1..7)`, so the min start is always
                    // exactly 1 and the max end is always exactly the molecule
                    // length: a 17 bp promoter came out of a shipped
                    // machine-readable format as `"start": 1, "end": 2686`,
                    // spanning the whole plasmid, with only `"segments": 2`
                    // beside it and the real coordinates unrecoverable. Worse,
                    // nothing about the record looks wrong. `extent` knows the
                    // wrap and reports it the way `Molecule::subseq` reads a
                    // pair — `end < start` means it crosses the origin — and
                    // falls back to the same min/max for an ordinary spliced
                    // join, where the min/max really is the extent.
                    let circular = mol.topology.is_circular();
                    let span = mol.span();
                    let feats: Vec<String> = mol
                        .features
                        .iter()
                        .map(|f| {
                            let (start, end) =
                                f.extent(span, circular).unwrap_or((f.start(), f.end()));
                            format!(
                                "{{{}: {}, {}: {}, {}: {}, {}: {}, {}: {}, {}: {}}}",
                                json_str("name"),
                                json_str(&f.name),
                                json_str("kind"),
                                json_str(&f.kind),
                                json_str("start"),
                                start,
                                json_str("end"),
                                end,
                                json_str("segments"),
                                f.segments.len(),
                                json_str("strand"),
                                json_str(match f.strand {
                                    pl_core::Strand::Forward => "+",
                                    pl_core::Strand::Reverse => "-",
                                    pl_core::Strand::Both => "both",
                                    pl_core::Strand::Unoriented => "none",
                                })
                            )
                        })
                        .collect();
                    out.push_str(&format!(
                        "  {{{}: {}, {}: {}, {}: {}, {}: {}, {}: {}, {}: {}, {}: {}, {}: {}, {}: {}, {}: {}, {}: {}, {}: {}, {}: [{}], {}: [{}], {}: [{}]}}",
                        json_str("file"), json_str(&path.display().to_string()),
                        json_str("format"), json_str(fmt.name()),
                        json_str("bp"), mol.len(),
                        json_str("declared_bp"), mol.declared_len.unwrap_or(0),
                        json_str("sequence_absent"), mol.seq.is_empty(),
                        json_str("records_in_file"), report.records,
                        json_str("span"), mol.span(),
                        json_str("circular"), mol.topology.is_circular(),
                        json_str("lowercase"), lower,
                        json_str("n_primers"), mol.primers.len(),
                        json_str("n_binding_sites"), sites,
                        json_str("n_features"), mol.features.len(),
                        json_str("features"), feats.join(", "),
                        json_str("notes"), notes.join(", "),
                        json_str("unrepresentable_notes"),
                        report.unrepresentable_notes.iter()
                            .map(|s| json_str(s)).collect::<Vec<_>>().join(", ")
                    ));
                }
            }
        }
        out.push_str("\n]");
        println!("{out}");
        // A read failure still exits non-zero: `reference/python/tests/
        // xcheck_rust.py` bails on a non-zero status, so returning 0 here would
        // turn a hard stop into a soft mismatch.
        if failed {
            return Err("one or more files could not be read".into());
        }
        return Ok(());
    }

    // A file that cannot be read is reported and the run carries on, exactly as
    // the `--json` branch above does.
    //
    // `read(path)?` propagated out of the loop, so `pl info missing.fa pUC19.gb
    // pET28a.gb` printed one OS error and summarised neither readable plasmid,
    // while the same argv with `--json` reported the failure *and* both records.
    // The parse-failure arm three lines below has always been per-file, so the
    // asymmetry lived inside one loop body. docs/AUDIT-2026-07.md:165 asks for
    // both branches to be fixed together "or you create a new asymmetry".
    // The exit status is unchanged: a read failure still ends non-zero.
    let mut failed = false;
    for path in &a.files {
        let data = match read(path) {
            Ok(d) => d,
            Err(e) => {
                eprintln!("pl: {e}");
                failed = true;
                continue;
            }
        };
        match load_with_report(&data) {
            Err(e) => println!("{}\n   ERROR: {e}\n", path.display()),
            Ok((mol, fmt, report)) => {
                note_self_contradiction(&path.display().to_string(), &mol);
                println!("{}", path.display());
                println!("   format     {}", fmt.name());
                if report.truncated() {
                    // Saying nothing here is how 1,879 features went missing
                    // from a 124-record file without anyone noticing.
                    println!(
                        "   records    {} in this file; showing the first",
                        report.records
                    );
                }
                if !report.unrepresentable_locations.is_empty() {
                    println!(
                        "   skipped    {} location(s) this reader cannot represent: {}",
                        report.unrepresentable_locations.len(),
                        report
                            .unrepresentable_locations
                            .iter()
                            .take(3)
                            .cloned()
                            .collect::<Vec<_>>()
                            .join(", ")
                    );
                }
                // Its own line with its own noun. Folding these into the
                // "location(s)" line above would have the CLI say something
                // false about coordinates. "part(s) of the notes block" rather
                // than "element(s) nested deeper" because the channel carries
                // three shapes — a nested element, a note's text after one and
                // an attribute on the `<Notes>` root — and a noun naming only
                // the first would misdescribe `Notes/Comments/text()`.
                if !report.unrepresentable_notes.is_empty() {
                    println!(
                        "   skipped    {} part(s) of the notes block this model cannot hold: {}",
                        report.unrepresentable_notes.len(),
                        report
                            .unrepresentable_notes
                            .iter()
                            .take(3)
                            .cloned()
                            .collect::<Vec<_>>()
                            .join(", ")
                    );
                }
                if mol.sequence_absent() {
                    println!(
                        "   length     {} bp DECLARED, but this file carries no bases",
                        mol.span()
                    );
                } else {
                    println!("   length     {} bp", mol.len());
                }
                println!("   topology   {}", mol.topology.as_str());
                match mol.gc_percent() {
                    Some(gc) => println!("   GC         {gc:.1}%"),
                    None => println!("   GC         n/a"),
                }
                let comp = mol.composition();
                if comp.other > 0 {
                    println!("   ambiguous  {} base(s) outside ACGT", comp.other);
                }
                let lower = mol.seq.iter().filter(|b| b.is_ascii_lowercase()).count();
                if lower > 0 {
                    println!("   lowercase  {lower} base(s) -- masked or low-confidence");
                }
                println!("   features   {}", mol.features.len());
                let sites: usize = mol.primers.iter().map(|p| p.sites.len()).sum();
                if !mol.primers.is_empty() {
                    println!(
                        "   primers    {} ({sites} binding site(s))",
                        mol.primers.len()
                    );
                }
                if fmt == Format::SnapGene {
                    if let Ok(doc) = snapgene::parse(&data) {
                        let total = doc.total_bytes();
                        let derived = doc.derived_bytes();
                        if total > 0 && derived > 0 {
                            println!(
                                "   container  {total} bytes, {:.0}% regenerable cache",
                                100.0 * derived as f64 / total as f64
                            );
                        }
                        if doc.history_present {
                            println!(
                                "   history    present{}",
                                if doc.history_compressed {
                                    " (xz-compressed)"
                                } else {
                                    ""
                                }
                            );
                        }
                    }
                }
                println!();
            }
        }
    }
    if failed {
        return Err("one or more files could not be read".into());
    }
    Ok(())
}

fn cmd_convert(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &["to", "outdir", "o"], &["stdout"])?;
    a.require_files()?;

    let to = a.get("to").unwrap_or("genbank").to_ascii_lowercase();
    #[derive(PartialEq)]
    enum Out {
        GenBank,
        Fasta,
        Dna,
    }
    let (ext, out_fmt) = match to.as_str() {
        "genbank" | "gb" | "gbk" => ("gb", Out::GenBank),
        "fasta" | "fa" | "fna" => ("fa", Out::Fasta),
        "dna" | "snapgene" => ("dna", Out::Dna),
        other => return Err(format!("unknown output format '{other}'")),
    };
    let is_gb = out_fmt == Out::GenBank;

    let outdir = a.get("outdir").or_else(|| a.get("o")).map(PathBuf::from);
    let to_stdout = a.has("stdout");
    let date = today();

    // Two inputs can share a basename. Silently overwriting one with the other
    // is data loss, so collisions get a suffix and are reported.
    let mut claimed: Vec<PathBuf> = Vec::new();
    let mut converted = 0usize;
    let mut renamed = 0usize;

    // One SnapGene container per stream.
    //
    // `--stdout` writes each payload back to back with no separator, which is
    // meaningful for GenBank and FASTA -- both are record streams -- and
    // silently corrupting for `.dna`. `snapgene::read_blocks` checks the HEADER
    // kind and magic only for the *first* block, so `pl convert a.gb b.gb --to
    // dna --stdout > merged.dna` parses without error: b's header is absorbed
    // as an ordinary block of a's document and `parse` applies blocks
    // last-writer-wins, leaving a's title over b's sequence and features. The
    // run printed nothing at all, because the summary below is inside
    // `if !to_stdout`.
    if to_stdout && out_fmt == Out::Dna && a.files.len() > 1 {
        return Err(format!(
            "--stdout would write {} SnapGene containers into one stream, and a reader takes the \
             result for one valid document with the first file's name over the last file's \
             sequence. Convert one file at a time, or drop --stdout.",
            a.files.len()
        ));
    }

    // Never write over a file that is still on the command line.
    //
    // The guard inside the loop compared the destination only against `path`,
    // the input of *that* iteration, and `claimed` only ever compared output
    // against output. Inputs are read and written one at a time, and
    // `locus_name` strips the extension, so `pl convert seqA.fa seqA.gb --to
    // genbank` computed `seqA.gb` from `seqA.fa`, saw no collision, and wrote
    // the FASTA-derived record over the user's `seqA.gb` -- which iteration 2
    // then read back and refused. The original record was already gone,
    // features and all, before the multi-record refusal above ever parsed it,
    // and the run still ended with "nothing was overwritten". Checked for every
    // input before anything is written, so a collision costs no files at all.
    if !to_stdout {
        for path in &a.files {
            let dir = destination_dir(path, &outdir);
            let dest = dir.join(format!("{}.{ext}", genbank::locus_name(&title_of(path))));
            if let Some(victim) = collides_with_input(&dest, &a.files) {
                return Err(format!(
                    "{}: converting to {ext} here would overwrite {}. \
                     Use --outdir <dir> to write elsewhere, or --stdout.",
                    path.display(),
                    if same_file(&victim, path) {
                        "the input file".to_string()
                    } else {
                        format!("{}, which is also being converted", victim.display())
                    }
                ));
            }
        }
    }

    for path in &a.files {
        let data = read(path)?;
        let (mol, _fmt, report) =
            load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
        note_self_contradiction(&path.display().to_string(), &mol);
        if report.truncated() {
            // Converting would write record 1 and silently discard the rest.
            // A 124-record 36 KB .gbk became a 28 KB single-record file with
            // 1,879 features gone, reported as success.
            return Err(format!(
                "{}: holds {} records and this would write only the first. Split the file first, or use --stdout to see what would be written.",
                path.display(),
                report.records
            ));
        }
        let title = title_of(path);
        // `.dna` is bytes rather than text, so the payload is a Vec<u8> for
        // all three formats and the destination logic below — which guards
        // against overwriting the input and against two inputs claiming one
        // output name — is shared rather than reimplemented per format.
        //
        // What the `.dna` writer deliberately omits is stated at
        // `snapgene::from_molecule`: the two regenerable caches, 78% of a
        // typical file and dangerous when stale, and the history tree, which
        // is a provenance graph this file does not have. Anything else missing
        // from the output is reported below rather than assumed absent — from
        // *both* directions, which took two goes to get right: what the writer
        // could not carry, and what the reader could not build in the first
        // place. Only the writer's half was wired at first, and the reader's
        // half is where a `.dna`'s nested citation goes.
        //
        // The `_reporting` variants, not `write`/`from_molecule`. Both writers
        // have filled a `Vec<String>` of un-writable items since block 5 was
        // implemented and both plain wrappers throw it away, so the only callers
        // of the reporting forms in this workspace were unit tests: a primer
        // binding site starting before base 1 was dropped by the `.dna` writer
        // and `pl convert` printed nothing and exited 0. docs/PLAN.md §6.4.5 is
        // blunt about which way this goes — "a writer that drops unknown blocks
        // while appearing to succeed is the single worst outcome in this
        // document".
        // Named for the severity it carries now that there are two. Every
        // message the `.dna` writer produces ends "not written", so its whole
        // report belongs here; checked, not assumed — grep the pushes in
        // `crates/pl-fileio/src/snapgene.rs`.
        let mut absent: Vec<String> = Vec::new();
        // The second severity, and empty for every format but GenBank —
        // nothing in the `.dna` writer is a reduction, so splitting its report
        // would invent a distinction it does not make.
        let mut reduced: Vec<String> = Vec::new();
        let bytes: Vec<u8> = match out_fmt {
            Out::GenBank => {
                let (text, rep) = genbank::write_reporting(&mol, &title, date);
                absent = rep.absent;
                reduced = rep.reduced;
                text.into_bytes()
            }
            Out::Fasta => fasta::write(&mol, &title, 70).into_bytes(),
            Out::Dna => {
                let (b, rep) = pl_fileio::snapgene::from_molecule_reporting(&mol);
                absent = rep;
                // What the SOURCE container held that this output does not, from
                // the same computation the GUI's lossiness modal uses. Without
                // it the two surfaces of one program described one write in two
                // ways: the GUI warned about the cloning history and the CLI
                // printed nothing at all, though `pl convert "pKoV.dna" --to
                // dna` turns a 17-block 75 kB file into a 4-block 15 kB one.
                //
                // Read back from the bytes just written rather than assumed:
                // "what this writer emits" is a property of the writer, and a
                // hardcoded list here would go stale the first time it gains a
                // block.
                if let (Ok(src), Ok(out)) = (
                    pl_fileio::snapgene::read_blocks(&data),
                    pl_fileio::snapgene::read_blocks(&b),
                ) {
                    let dropped = pl_fileio::snapgene::dropped_blocks(&src, &out);
                    let (cache, real): (Vec<_>, Vec<_>) =
                        dropped.into_iter().partition(|d| d.derived);
                    if let Some(s) = pl_fileio::snapgene::dropped_summary(&real) {
                        eprintln!(
                            "pl: {}: the source holds blocks this writer does not carry, and \
                             they are not in the output: {s}",
                            path.display()
                        );
                    }
                    if let Some(s) = pl_fileio::snapgene::dropped_summary(&cache) {
                        eprintln!(
                            "pl: {}: not written because SnapGene rebuilds them: {s}",
                            path.display()
                        );
                    }
                }
                b
            }
        };
        // All four loss channels, in `note_output_losses` so that `pl annotate
        // --genbank` — which writes the same record with the same writer — says
        // the same things. It said none of them until this was shared.
        note_output_losses(
            &path.display().to_string(),
            ext,
            &absent,
            &reduced,
            &report,
            &mol,
            is_gb,
        );

        if to_stdout {
            use std::io::Write;
            std::io::stdout()
                .write_all(&bytes)
                .map_err(|e| format!("stdout: {e}"))?;
            converted += 1;
            continue;
        }

        let dir = destination_dir(path, &outdir);
        std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;

        let stem = genbank::locus_name(&title);
        let mut dest = dir.join(format!("{stem}.{ext}"));

        // The unsuffixed destination was cleared against every input before the
        // loop started. A *suffixed* one has to be cleared here, because
        // `seqA-2.gb` can be a file on the command line too.
        if claimed.contains(&dest) {
            let mut n = 2;
            loop {
                let candidate = dir.join(format!("{stem}-{n}.{ext}"));
                if !claimed.contains(&candidate)
                    && collides_with_input(&candidate, &a.files).is_none()
                {
                    dest = candidate;
                    break;
                }
                n += 1;
            }
            renamed += 1;
        }
        claimed.push(dest.clone());
        std::fs::write(&dest, &bytes).map_err(|e| format!("{}: {e}", dest.display()))?;

        println!(
            "{:>10} bp  {:>8}  {:>4} feat  {}",
            mol.span(),
            mol.topology.as_str(),
            mol.features.len(),
            dest.display()
        );
        converted += 1;
    }

    if !to_stdout {
        eprintln!("\nconverted {converted} file(s)");
        if renamed > 0 {
            eprintln!(
                "{renamed} output name(s) were suffixed because inputs shared a basename -- \
                 nothing was overwritten"
            );
        }
    }
    Ok(())
}

fn cmd_digest(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &["enzyme", "absent-from"],
        &["unique", "non-cutters", "json"],
    )?;
    a.require_files()?;
    let path = &a.files[0];
    let data = read(path)?;
    let (mol, _, report) =
        load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
    note_first_record_only(&path.display().to_string(), &report, "digested");
    if mol.seq.is_empty() {
        return Err(format!("{}: no bases to digest", path.display()));
    }

    let wanted = a.get_all("enzyme");
    let mut results = pl_enzymes::digest_all(&mol);
    if !wanted.is_empty() {
        // Every name is resolved before anything is digested, because the guard
        // that used to stand here was per *call* and not per *name*: `retain`
        // followed by `if results.is_empty()` only fires when EVERY name is
        // unknown, so `pl digest x.fa --enzyme HaeIII --enzyme EcoRI` printed
        // the EcoRI row, exited 0, and dropped HaeIII without a word. The
        // answer was then a statement about one enzyme wearing the heading of
        // two. DpnI and HaeIII are both absent from the 58-row table and are
        // both ordinary things to ask for, so this is reachable by typing a
        // real enzyme name rather than by mistyping one.
        //
        // All the misses are named at once — a caller who got three names wrong
        // should not have to run this three times. `by_name` and `digest_all`
        // search the same `ENZYMES` table with the same case-insensitive
        // comparison, so no name that resolves here can vanish in the retain
        // below. bins/pl-mcp and crates/pl-py already resolved per name; this
        // was the last of the three that did not.
        let missing: Vec<&str> = wanted
            .iter()
            .copied()
            .filter(|w| pl_enzymes::by_name(w).is_none())
            .collect();
        if !missing.is_empty() {
            return Err(format!(
                "no enzyme named {} in the built-in set of {}. `pl digest {}` \
                 with no --enzyme lists every one of them",
                missing.join(", "),
                pl_enzymes::ENZYMES.len(),
                path.display()
            ));
        }
        results.retain(|d| wanted.iter().any(|w| w.eq_ignore_ascii_case(d.enzyme.name)));
    }
    if a.has("unique") {
        results.retain(|d| d.is_unique_cutter());
    }
    if a.has("non-cutters") {
        results.retain(|d| d.is_non_cutter());
    }

    // THE QUESTION A CLONER ACTUALLY ASKS.
    //
    // `--unique` answers "what cuts this once", which is half of it. The other
    // half is "and leaves my insert alone", and that is a statement about a
    // SECOND molecule -- so no amount of filtering one digest can produce it,
    // which is why this tree could report unique cutters and still not answer
    // the question the Enzymes tab exists to serve.
    //
    // `pl digest vector.gb --unique --absent-from insert.gb` is the whole of
    // it: cuts the backbone exactly once, never touches what is going into it.
    let mut absent_note = String::new();
    if let Some(other) = a.get("absent-from") {
        let other_path = std::path::PathBuf::from(other);
        let other_data = read(&other_path)?;
        let (other_mol, _, other_report) =
            load_with_report(&other_data).map_err(|e| format!("{}: {e}", other_path.display()))?;
        note_first_record_only(
            &other_path.display().to_string(),
            &other_report,
            "checked for sites",
        );
        if other_mol.seq.is_empty() {
            return Err(format!(
                "{}: no bases, so nothing can be shown to be absent from it",
                other_path.display()
            ));
        }
        // An enzyme is kept only when the other molecule has NO site for it.
        // Computed from a full digest of that molecule rather than from a
        // motif search, so the topology of the insert is honoured: a site that
        // only exists across the origin of a circular insert is a site.
        let in_other = pl_enzymes::digest_all(&other_mol);
        results.retain(|d| {
            in_other
                .iter()
                .find(|o| o.enzyme.name == d.enzyme.name)
                .map(|o| o.positions.is_empty())
                // An enzyme missing from the other digest entirely cannot be
                // shown to be absent, so it is dropped rather than assumed.
                // The two digests come from the same table, so this is
                // unreachable today and is not a licence to change that.
                .unwrap_or(false)
        });
        absent_note = format!(
            " · absent from {} ({} bp)",
            title_of(&other_path),
            other_mol.len()
        );
    }

    if a.has("json") {
        // Positions are 1-based indices of the base 3' of the nick, matching
        // Biopython's Restriction module so comparison is a plain equality.
        let items: Vec<String> = results
            .iter()
            .map(|d| {
                let pos: Vec<String> = d.positions.iter().map(u64::to_string).collect();
                format!(
                    "  {{{}: {}, {}: {}, {}: [{}]}}",
                    json_str("enzyme"),
                    json_str(d.enzyme.name),
                    json_str("site"),
                    json_str(d.enzyme.site),
                    json_str("positions"),
                    pos.join(", ")
                )
            })
            .collect();
        println!(
            "{{{}: {}, {}: {}, {}: {},\n {}: [\n{}\n ]}}",
            json_str("file"),
            json_str(&title_of(path)),
            json_str("bp"),
            mol.len(),
            json_str("circular"),
            mol.topology.is_circular(),
            json_str("digests"),
            items.join(",\n")
        );
        return Ok(());
    }

    println!(
        "{} -- {} bp {}{absent_note}\n",
        title_of(path),
        mol.len(),
        mol.topology.as_str()
    );
    println!(
        "{:<10} {:>5}  {:<28} largest fragments",
        "enzyme", "cuts", "positions"
    );
    for d in &results {
        if d.positions.is_empty() && !a.has("non-cutters") {
            continue;
        }
        let pos: Vec<String> = d.positions.iter().take(6).map(u64::to_string).collect();
        let mut shown = pos.join(", ");
        if d.positions.len() > 6 {
            shown.push_str(", ...");
        }
        let frags = d.fragments(mol.len(), mol.topology);
        let f: Vec<String> = frags.iter().take(4).map(u64::to_string).collect();
        println!(
            "{:<10} {:>5}  {:<28} {}",
            d.enzyme.name,
            d.count(),
            shown,
            f.join(" / ")
        );
    }

    let uniq = results.iter().filter(|d| d.is_unique_cutter()).count();
    let non = results.iter().filter(|d| d.is_non_cutter()).count();
    println!(
        "\n{uniq} unique cutter(s), {non} non-cutter(s), from {} enzymes",
        results.len()
    );
    Ok(())
}

fn cmd_blocks(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &[], &[])?;
    a.require_files()?;
    let path = &a.files[0];
    let data = read(path)?;
    if detect(&data) != Some(Format::SnapGene) {
        return Err(format!("{}: not a SnapGene .dna file", path.display()));
    }
    let doc = snapgene::parse(&data).map_err(|e| e.to_string())?;
    let total = doc.total_bytes().max(1);

    println!(
        "{}  --  {} bytes in {} blocks\n",
        title_of(path),
        doc.total_bytes(),
        doc.blocks.len()
    );
    println!(
        "{:>4}  {:<20} {:>10} {:>7}",
        "type", "meaning", "bytes", "share"
    );
    for b in &doc.blocks {
        let meaning = match b.kind {
            snapgene::block::SEQUENCE => "sequence",
            snapgene::block::CUTSITE_CACHE => "cut-site cache",
            snapgene::block::ENZYME_TABLE => "enzyme table",
            snapgene::block::PRIMERS => "primers",
            snapgene::block::NOTES => "notes",
            snapgene::block::HISTORY_TREE => "history tree",
            snapgene::block::EXTRA_PROPS => "extra properties",
            snapgene::block::HEADER => "header",
            snapgene::block::FEATURES => "features",
            snapgene::block::HISTORY_NODE => "history node",
            _ => "unknown",
        };
        println!(
            "{:>4}  {:<20} {:>10} {:>6.1}%{}",
            b.kind,
            meaning,
            b.size_on_disk(),
            100.0 * b.size_on_disk() as f64 / total as f64,
            if b.is_derived() { "   regenerable" } else { "" }
        );
    }
    let derived = doc.derived_bytes();
    println!(
        "\n{:.0}% of this file is a cache of (sequence x enzyme set) and is a pure function \
         of data held elsewhere in it.",
        100.0 * derived as f64 / total as f64
    );
    Ok(())
}

/// SEGUID v2 checksums for a molecule.
///
/// Reports the form whose invariances are the molecule's own: `cdseguid` for a
/// circular duplex, `ldseguid` for a linear one.
///
/// `--stdin-json` takes `[{"label":..,"seq":..}]` and emits all five forms for
/// each. That mode exists for the cross-check against the reference
/// implementation, not for interactive use.
fn cmd_checksum(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &[], &["stdin-json"])?;

    if a.has("stdin-json") {
        let mut input = String::new();
        std::io::Read::read_to_string(&mut std::io::stdin(), &mut input)
            .map_err(|e| e.to_string())?;
        let mut out = Vec::new();
        for (label, seq) in parse_label_seq_json(&input)? {
            let rc =
                String::from_utf8_lossy(&pl_core::reverse_complement(seq.as_bytes())).into_owned();
            let f = |r: Result<String, pl_core::seguid::Error>| match r {
                Ok(v) => json_str(&v),
                Err(e) => json_str(&format!("ERROR: {e}")),
            };
            out.push(format!(
                "{{{}: {}, {}: {}, {}: {}, {}: {}, {}: {}, {}: {}}}",
                json_str("label"),
                json_str(&label),
                json_str("seguid"),
                f(pl_core::seguid::seguid(&seq)),
                json_str("lsseguid"),
                f(pl_core::lsseguid(&seq)),
                json_str("csseguid"),
                f(pl_core::csseguid(&seq)),
                json_str("ldseguid"),
                f(pl_core::ldseguid(&seq, &rc)),
                json_str("cdseguid"),
                f(pl_core::cdseguid(&seq, &rc)),
            ));
        }
        println!("[{}]", out.join(",\n "));
        return Ok(());
    }

    a.require_files()?;
    for path in &a.files {
        let data = read(path)?;
        let (mol, _, report) =
            load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
        // SEGUID is defined over unambiguous uppercase DNA. Say what was done
        // rather than quietly folding case or dropping ambiguity codes: a
        // checksum is an identity claim, and a silently altered input makes it
        // a false one.
        let seq: String = String::from_utf8_lossy(&mol.seq).to_uppercase();
        println!("{}", title_of(path));
        // Dropped records are exactly that kind of silent alteration, and this
        // is the one identity-asserting verb that used to skip the check. An
        // 8-contig Plasmidsaurus `assemblies.fa` printed the file's basename
        // and one ldseguid/lsseguid pair from contig 1, shape-identical to a
        // single-record file's output, and the user filed that checksum as the
        // identity of the whole file. On stdout beside the checksum, not on
        // stderr, because the claim and its scope have to travel together
        // through a redirect.
        if report.truncated() {
            println!(
                "   records    {} in this file; the checksum below covers only the first",
                report.records
            );
        }
        if seq.is_empty() {
            println!("   no sequence to checksum");
            continue;
        }
        if let Some(bad) = seq.chars().find(|c| !matches!(c, 'A' | 'C' | 'G' | 'T')) {
            println!("   contains {bad:?}; SEGUID is defined over unambiguous DNA only");
            continue;
        }
        let lower = mol.seq.iter().filter(|b| b.is_ascii_lowercase()).count();
        if lower > 0 {
            println!("   note: {lower} lowercase base(s) upper-cased for the checksum");
        }
        let rc = String::from_utf8_lossy(&pl_core::reverse_complement(seq.as_bytes())).into_owned();
        let duplex = if mol.topology.is_circular() {
            pl_core::cdseguid(&seq, &rc)
        } else {
            pl_core::ldseguid(&seq, &rc)
        };
        match duplex {
            Ok(v) => println!("   {v}"),
            Err(e) => println!("   {e}"),
        }
        match pl_core::lsseguid(&seq) {
            Ok(v) => println!("   {v}   (this strand alone)"),
            Err(e) => println!("   lsseguid: {e}"),
        }
    }
    Ok(())
}

/// Which cutters `pl export` puts on the figure.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sites {
    Unique,
    Dual,
    All,
    None,
}

impl Sites {
    /// Every `(enzyme, cut position)` this filter admits, and what it excluded.
    ///
    /// Sorted by position and then by name so the figure is byte-identical for
    /// identical input, which is the whole point of `pl-draw`.
    ///
    /// The `Disclosure` comes back with it because the filter is the only thing
    /// that knows what it turned away, and the figure is where that has to be
    /// said: `--sites unique` is the default, so `pl export` on the user's own
    /// plasmid omitted twelve dual and six multi cutters and neither the SVG nor
    /// stderr mentioned any of them. A dual cutter is exactly what you reach for
    /// to excise an insert.
    fn of(self, mol: &pl_core::Molecule) -> (Vec<(String, u64)>, pl_draw::ring::Disclosure) {
        let mut out: Vec<(String, u64)> = Vec::new();
        let mut d = pl_draw::ring::Disclosure::default();
        for r in pl_enzymes::digest_all(mol) {
            let n = r.count();
            if n == 0 {
                continue;
            }
            d.cutters += 1;
            let keep = match self {
                Sites::Unique => n == 1,
                Sites::Dual => (1..=2).contains(&n),
                Sites::All => true,
                Sites::None => false,
            };
            if keep {
                out.extend(r.positions.iter().map(|p| (r.enzyme.name.to_string(), *p)));
            } else if n == 1 {
                // A single cutter the filter turned away, which only `--sites
                // none` produces. Without this arm it fell through to `multi`,
                // and pKoV exported `0 of 40 cutters labelled · 12 dual, 28
                // multi not drawn` — 22 of those 28 cut exactly once — while
                // `closes()` passed, because the sum reached 40 over the wrong
                // classes. See `ring::Disclosure::single`.
                d.single += 1;
            } else if n == 2 {
                d.dual += 1;
            } else {
                d.multi += 1;
            }
        }
        // `--sites dual` admits both, so nothing is a "dual cutter not drawn";
        // the buckets have to describe this filter and not the default one.
        out.sort_by(|a, b| a.1.cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
        (out, d)
    }
}

/// Render each molecule's map to a standalone figure: SVG, PDF, EPS or PNG.
///
/// SVG is the default, and the reason is unchanged by the other three: a map is
/// a figure, it goes into a paper at whatever width the journal asks for, and
/// only a vector form survives being scaled there. The SVG is self-contained —
/// no external stylesheet, no font file, no script — so it opens in
/// Illustrator, Inkscape and a browser alike. `--pdf` and `--eps` are the other
/// two vector forms. `--png` is the raster one, and it exists because some
/// submission systems take nothing else.
///
/// THIS BLOCK USED TO ARGUE THE OPPOSITE — "SVG rather than PNG because a map
/// is a figure ... and a raster of it does not" — and it was attached to
/// [`Sites`] rather than to this function, because the two doc runs had been
/// written with no blank line between them. So the rationale documented a
/// four-variant cutter filter, and it argued against a flag this file's own
/// usage line advertises. `Sites` is private, so a rustdoc reader would never
/// have seen the join; only somebody reading the source, who would have read it
/// as policy. `the_export_rationale_is_attached_to_the_export_verb` pins both
/// halves.
///
/// # What this function enforces that the other export paths do not
///
/// - `--dpi` is 72 to 2400 and defaults to 300. **Refused, not clamped**: a
///   figure quietly written at a resolution nobody asked for is a figure
///   somebody sends to a publisher believing otherwise. 72 is the floor
///   because below it the raster is coarser than the points the scene is
///   measured in; 2400 the ceiling because a double-column figure is already
///   about 17,000 px across there.
/// - `--dpi` without `--png` is an error. SVG, PDF and EPS have no resolution
///   to set, and a flag that is accepted and discarded is how a user comes to
///   believe a file is 600 dpi.
/// - At most one of `--png`, `--pdf`, `--eps`. One figure is written per
///   input, so a second format flag is doing nothing and nothing on screen
///   says which.
///
/// Printed width comes from `--mm`, or from `--journal` with `--column`, for
/// all four formats alike — one `page::Fit`, so they cannot disagree about what
/// 89 mm means. Only the PNG turns that width into a pixel count, and `pHYs` is
/// where it records the resolution it did so at, because a raster that does not
/// carry its own resolution arrives in a manuscript at whatever size the layout
/// program guesses.
fn cmd_export(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &[
            "outdir", "o", "width", "height", "mm", "journal", "column", "sites", "dpi",
        ],
        &["pdf", "eps", "png", "stdout", "no-ruler", "check-contrast"],
    )?;
    a.require_files()?;

    let num = |name: &str, default: f64| -> Result<f64, String> {
        match a.get(name) {
            None => Ok(default),
            Some(v) => v
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite() && (16.0..=20000.0).contains(v))
                .ok_or_else(|| format!("--{name} '{v}' is not a size between 16 and 20000")),
        }
    };
    let base_opts = pl_draw::Options {
        width: num("width", 720.0)?,
        height: num("height", 720.0)?,
        ruler: !a.has("no-ruler"),
        ..Default::default()
    };

    // Which restriction sites go on the figure.
    //
    // `pl-draw` held no reference to an enzyme anywhere, so every exported map
    // had none: a user reads 22 unique cutters off the desktop map, exports the
    // figure, and gets a picture with nothing to plan a digest from. `unique`
    // is the default because it is the rule the desktop map applies, so the two
    // produce the same figure for the same molecule.
    //
    // Refused positively, the way `--column`, `--topology`, `--salt` and `--to`
    // all are: a mistyped filter that silently means something else is how a
    // user comes to believe a site is absent.
    let sites = match a.get("sites").map(|s| s.to_ascii_lowercase()) {
        None => Sites::Unique,
        Some(v) if v == "unique" => Sites::Unique,
        Some(v) if v == "dual" => Sites::Dual,
        Some(v) if v == "all" => Sites::All,
        Some(v) if v == "none" => Sites::None,
        Some(v) => return Err(format!("--sites {v:?}: expected unique, dual, all or none")),
    };

    // Physical size. A figure exported at "720 pixels" arrives in a manuscript
    // as whatever width the template gives it, and every label scales with it:
    // an 8 pt name at half size is 4 pt, below every journal's floor, which is
    // invisible on screen and caught by a copy editor.
    let journal = match a.get("journal") {
        Some(j) => Some(pl_draw::page::preset(j).ok_or_else(|| {
            format!(
                "--journal {j:?}: known presets are {}",
                pl_draw::page::PRESETS
                    .iter()
                    .map(|p| p.name)
                    .collect::<Vec<_>>()
                    .join(", ")
            )
        })?),
        None => None,
    };
    // Every value that was not the exact lowercase `double` used to select the
    // single-column width in silence, so `--column Double` — with `--journal`
    // next door accepting `Nature` case-insensitively — exported the EPS at
    // 89 mm instead of the requested 183 (measured: BoundingBox 0 0 253 253
    // rather than 0 0 519 519) and then ran the journal's type floor against the
    // wrong width, printing "smallest type is 3.0 pt, below nature's 5 pt
    // minimum / raise --font-size, drop labels, or use --column double" — the
    // remedy the user believed they had just applied. Refused positively, the
    // way `--topology`, `--salt`, `--mode`, `--state` and `--to` all are.
    let double = match a.get("column") {
        None => false,
        Some(v) if v.eq_ignore_ascii_case("double") => true,
        Some(v) if v.eq_ignore_ascii_case("single") => false,
        Some(v) => return Err(format!("--column {v:?}: expected single or double")),
    };
    // ... and a `--column` nothing reads is no better than a mistyped one: the
    // width comes from `--mm` when it is given and from the journal preset
    // otherwise, so with `--mm`, or with no preset at all, this flag was
    // accepted and discarded.
    if a.has("column") {
        if a.has("mm") {
            return Err(
                "--column and --mm both set the printed width; --mm wins, so passing \
                        both means one of them is not doing what you think. Give one."
                    .into(),
            );
        }
        if journal.is_none() {
            return Err(
                "--column picks between a journal's single- and double-column widths, \
                        so it needs --journal <name>. Use --mm <width> to set a width directly."
                    .into(),
            );
        }
    }
    let width_mm: Option<f64> = match (a.get("mm"), journal) {
        (Some(v), _) => Some(
            v.parse::<f64>()
                .ok()
                .filter(|x| (5.0..=500.0).contains(x))
                .ok_or_else(|| format!("--mm {v:?}: expected 5 to 500"))?,
        ),
        (None, Some(p)) => Some(if double { p.double_mm } else { p.single_mm }),
        (None, None) => None,
    };

    // Resolution, for the one format that has any.
    //
    // Refused rather than clamped, and refused positively: a figure quietly
    // exported at a dpi nobody asked for is a figure somebody sends to a
    // publisher believing otherwise. 72 is the floor because below it the
    // raster is coarser than the points the scene is measured in; 2400 is the
    // ceiling because a full-width figure at 2400 dpi is already 17,000 px
    // across and no press asks for more.
    //
    // THIS BAND BOUNDS ONE FLAG, NOT THE CANVAS. So do `--mm`'s and
    // `--width`/`--height`'s. The canvas is their product, and 2400 dpi at a
    // double column — the very figure the sentence above uses to justify the
    // ceiling — is 17,291 px square, 299 megapixels, 11 GB of live heap. That
    // is caught by `pl_draw::MAX_PIXELS` where the pixels are about to be
    // allocated, with the dimensions and a dpi that fits in the message. It is
    // not caught here, because at this point the scene does not exist yet and
    // the aspect ratio that decides the height is not known.
    let dpi: f64 = match a.get("dpi") {
        None => 300.0,
        Some(v) => v
            .parse::<f64>()
            .ok()
            .filter(|d| (72.0..=2400.0).contains(d))
            .ok_or_else(|| format!("--dpi {v:?}: expected 72 to 2400"))?,
    };
    if a.has("dpi") && !a.has("png") {
        return Err(
            "--dpi sets a raster's resolution, and SVG, PDF and EPS have none. \
             Add --png, or drop --dpi."
                .into(),
        );
    }
    // Two format flags means one of them is being ignored and the user cannot
    // tell which. The same refusal `--column` and `--mm` already get.
    let picked: Vec<&str> = ["png", "pdf", "eps"]
        .into_iter()
        .filter(|f| a.has(f))
        .collect();
    if picked.len() > 1 {
        return Err(format!(
            "--{} both name an output format, and one figure is written per input, \
             so one of them is doing nothing. Give one.",
            picked.join(" and --")
        ));
    }

    let outdir = a.get("outdir").or_else(|| a.get("o")).map(PathBuf::from);
    let to_stdout = a.has("stdout");
    let mut claimed: Vec<PathBuf> = Vec::new();
    let (mut written, mut renamed) = (0usize, 0usize);

    // One picture per stream, for every format this verb writes.
    //
    // `--stdout` wrote each payload back to back with no separator and no
    // file-count check: two `<svg>` roots is not well-formed XML, a second PDF
    // leaves a trailing xref pointing into the first document, and EPS is one
    // document structure too. Nothing downstream reports the concatenation, and
    // the run summary is inside `if !to_stdout`, so the whole run said nothing.
    if to_stdout && a.files.len() > 1 {
        return Err(format!(
            "--stdout writes one figure to one stream, and {} inputs would be concatenated into a \
             file no viewer reads as {} pictures. Export one file at a time, or use --outdir <dir>.",
            a.files.len(),
            a.files.len()
        ));
    }

    // Never write over a file that is still on the command line. Same defect,
    // same fix, same reasoning as `cmd_convert`: `pl export map.gb map.svg`
    // wrote the map over the user's `map.svg` in iteration 1 and only then
    // discovered, in iteration 2, that `map.svg` is not a sequence file.
    if !to_stdout {
        let ext = if a.has("eps") {
            "eps"
        } else if a.has("pdf") {
            "pdf"
        } else if a.has("png") {
            "png"
        } else {
            "svg"
        };
        for path in &a.files {
            let dir = destination_dir(path, &outdir);
            let dest = dir.join(format!("{}.{ext}", genbank::locus_name(&title_of(path))));
            if let Some(victim) = collides_with_input(&dest, &a.files) {
                return Err(format!(
                    "{}: writing the map here would overwrite {}. Use --outdir <dir> or --stdout.",
                    path.display(),
                    if same_file(&victim, path) {
                        "the input".to_string()
                    } else {
                        format!("{}, which is also an input", victim.display())
                    }
                ));
            }
        }
    }

    for path in &a.files {
        let data = read(path)?;
        let (mol, _fmt, report) =
            load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
        if report.truncated() {
            // One file, one picture. Drawing record 1 and calling the result
            // "the map of this file" is the same silent-truncation mistake
            // `convert` had.
            return Err(format!(
                "{}: holds {} records and this would draw only the first. Split the file first.",
                path.display(),
                report.records
            ));
        }

        // One `Options` per file: the title, the site list and the disclosure
        // line are properties of *this* molecule, not of the run.
        let (site_list, filtered) = sites.of(&mol);
        let mut opts = pl_draw::Options {
            title: Some(pl_fileio::caption_of(&title_of(path)).to_string()),
            sites: site_list,
            ..base_opts.clone()
        };
        // Built in two passes, because the line has to name how many labels the
        // figure could not fit and only placing them answers that.
        //
        // Exact rather than approximate, and for a DIFFERENT reason in each of
        // the two figures. On the ring the note reaches only `centre_room` ->
        // `keep_clear` -> the ruler's radius, and nothing there feeds back into
        // the reserve, the geometry or the packing. On the track it reaches the
        // caption, which is one of the four terms deciding how many rows of
        // labels there is room for — so `linear::scene` reserves the note's line
        // in that arithmetic whether or not a note exists, which is the one
        // thing in that figure deliberately not measured from what is drawn.
        // Without the reservation, pass one on a 6 kb track at 720 x 180 counted
        // 33 named enzymes and the figure that went out named 24, with
        // `Disclosure::closes` passing on both. Both halves are asserted, by
        // `the_note_does_not_change_what_it_counts` and its `..._on_a_track_either`
        // sibling, rather than left as a claim in a comment.
        let note = {
            let (_, first) = pl_draw::scene(&mol, opts.clone());
            let d = pl_draw::ring::Disclosure {
                labelled: first.sites_named,
                hidden: first.sites_dropped,
                shortened: first.sites_shortened,
                ..filtered
            };
            // The invariant, checked and not assumed: every cutting enzyme in
            // exactly one bucket. A line whose arithmetic does not close tells
            // the reader enzymes went missing that did not.
            debug_assert!(d.closes(), "{d:?} does not account for every cutter");
            (d.cutters > 0).then_some(d)
        };
        // On stderr as well as in the figure, because a filter that hides is the
        // one thing this command must not be quiet about — and stderr has no
        // width limit, so it always gets the long form.
        if let Some(d) = &note {
            eprintln!("pl: {}: {}", path.display(), d.long());
        }
        opts.note = note;

        // `map_*`, NOT `circular_*`: the figure is whichever shape the molecule
        // is. Every FASTA, every assembly and every PCR product is linear, and
        // until `pl_draw::linear` existed all four formats wrote them as a ring
        // with a notch in it. The EPS branch has always gone through
        // `pl_draw::scene` and so followed the topology the moment `scene`
        // learned to; the other three named the circle in the call and would
        // have kept drawing one, which would have made `--eps` a different
        // picture from `--pdf` of the same file.
        let as_pdf = a.has("pdf");
        let as_eps = a.has("eps");
        let as_png = a.has("png");
        let (bytes, drawn, font) = if as_eps {
            let (scene, d) = pl_draw::scene(&mol, opts.clone());
            let fit = width_mm.map(|mm| pl_draw::page::Fit::to_width_mm(&scene, mm));
            let (text, f) = pl_draw::eps::to_eps(&scene, fit.map_or(1.0, |f| f.scale));
            (text.into_bytes(), d, Some(f))
        } else if as_pdf {
            let (b, d, f) = pl_draw::map_pdf(&mol, opts.clone());
            (b, d, Some(f))
        } else if as_png {
            // White -- `pl_draw::PAPER` as bytes, which is the same ground the
            // other three writers paint and the same one `--check-contrast`
            // audits against a few lines down. A transparent figure would make
            // that audit a claim about a background the file does not have.
            // Bytes rather than the constant because `map_png_at` takes an RGB
            // triple: a raster has no hex strings in it.
            //
            // REFUSED RATHER THAN ATTEMPTED when the canvas is past
            // `pl_draw::MAX_PIXELS`. Every band above is on one flag and the
            // canvas is their product, so `--journal nature --column double
            // --dpi 2400` clears all of them and still asks for 11 GB. The
            // error carries the dimensions, the ceiling and a dpi that fits.
            // The whole run stops rather than this one file, because the flags
            // that caused it are the same for every input.
            let (b, d, r) = pl_draw::map_png_at(&mol, opts.clone(), width_mm, dpi, [255, 255, 255])
                .map_err(|e| format!("{}: {e}", path.display()))?;
            // Neither of these is allowed to be silent. A label that lost a
            // glyph and a colour that did not parse are both defects in the
            // picture that nothing downstream will mention.
            for s in &r.unencodable {
                eprintln!(
                    "pl: {}: {s:?} holds a character the figure's typeface cannot draw",
                    path.display()
                );
            }
            for c in &r.unparsed_colours {
                eprintln!(
                    "pl: {}: {c:?} is not a colour this renderer reads, so it was not drawn",
                    path.display()
                );
            }
            (b, d, None)
        } else {
            let (s, d) = pl_draw::map_svg(&mol, opts.clone());
            (s.into_bytes(), d, None)
        };

        // Contrast, measured against the background the figure is drawn on.
        // Feature colours come out of the file, so this is not something the
        // renderer can simply fix -- but an unreadable label is a defect in the
        // figure whoever authored the colour, and saying so is the only way it
        // gets noticed before print.
        //
        // `pl_draw::PAPER`, NOT A LITERAL `"#ffffff"`. The number this line
        // computes is only worth as much as the agreement between the colour it
        // audits against and the colour the writer above actually painted, and
        // two spellings of one fact is how that agreement breaks. It had already
        // broken once: until 2026-08-14 `pdf::pdf_at` painted nothing at all
        // while this line certified its ink against white, so `--pdf
        // --check-contrast` printed a pass about a background the file did not
        // have. All four writers now take the ground from that constant, and so
        // does this.
        //
        // And the passing line NAMES it. A bare `contrast ok (WCAG 2.2 AA)` is
        // byte-identical for a figure painted white, a figure painted nothing
        // and a figure painted something else -- so it certified the transparent
        // PDF in exactly the words it certified the SVG, and no reader of either
        // could tell which they had. `#ffffff` reached stdout only on a FAILING
        // line, which is the one case where the reader can already see the
        // colour.
        if a.has("check-contrast") {
            let (scene, _) = pl_draw::scene(&mol, opts.clone());
            let scale =
                width_mm.map_or(1.0, |mm| pl_draw::page::Fit::to_width_mm(&scene, mm).scale);
            let findings = pl_draw::contrast::audit(&scene, pl_draw::PAPER, scale);
            if findings.is_empty() {
                eprintln!(
                    "pl: {}: contrast ok on {} (WCAG 2.2 AA)",
                    path.display(),
                    pl_draw::PAPER
                );
            }
            for f in findings.iter().take(12) {
                eprintln!(
                    "pl: {}: {:.2}:1 needs {:.1}:1 — {} {} on {}",
                    path.display(),
                    f.ratio,
                    f.required,
                    f.foreground,
                    if f.what.is_empty() { "shape" } else { &f.what },
                    f.background
                );
            }
            if findings.len() > 12 {
                eprintln!("pl: {}: and {} more", path.display(), findings.len() - 12);
            }
        }

        // The check the physical size exists for. Report it once per file,
        // whatever the format, because it is a property of the figure and not
        // of the encoder.
        // A raster's resolution is the other half of its physical size, and
        // `min_dpi_line_art` has sat on `Preset` since it was written with
        // nothing reading it. A PNG under a journal's floor is the failure this
        // whole row of the roadmap is about, so it is said out loud.
        if as_png {
            if width_mm.is_some() {
                // `png_budget`, NOT `page::Fit::pixels`. The two are different
                // roundings and disagree by a pixel on most of their domain:
                // `Fit` rounds each axis against the printed size on its own,
                // while the canvas takes its scale from the ALREADY ROUNDED
                // width and rounds the height against that. Swept over five
                // aspect ratios x `--mm` 20..=200 x `--dpi` {72, 150, 300,
                // 600}, 1,063 of 3,620 combinations differ — 656 with the file
                // taller than `Fit` reports and 407 shorter. `--width 720
                // --height 540 --mm 96 --dpi 300` printed 1134 x 850 while
                // IHDR said 1134 x 851.
                //
                // A figure sized to a journal's pixel requirement is sized
                // against this line, so it has to be the file's own number.
                // `png_budget` is what `png_at` sized the canvas with, and it
                // costs no pixels to ask again. `Oversize` carries the same two
                // dimensions, so the `Err` arm reports rather than panics —
                // though it is unreachable here, the export above having
                // already returned on it.
                let (scene, _) = pl_draw::scene(&mol, opts.clone());
                let (w, h) =
                    pl_draw::png_budget(&scene, width_mm, dpi).unwrap_or_else(|o| (o.w, o.h));
                eprintln!("pl: {}: {w} x {h} px at {dpi:.0} dpi", path.display());
            } else {
                eprintln!(
                    "pl: {}: {dpi:.0} dpi, but no printed width was given, so the \
                     figure has no physical size for that to be a resolution OF. \
                     Add --mm <width> or --journal <name>.",
                    path.display()
                );
            }
            if let Some(p) = journal {
                if dpi < p.min_dpi_line_art {
                    eprintln!(
                        "pl: {}: {dpi:.0} dpi is below {}'s {:.0} dpi minimum for line \
                         art / raise --dpi, or export SVG, PDF or EPS, which have no \
                         resolution and are what this publisher prefers",
                        path.display(),
                        p.name,
                        p.min_dpi_line_art
                    );
                }
            }
        }

        if let Some(mm) = width_mm {
            let (scene, _) = pl_draw::scene(&mol, opts.clone());
            let fit = pl_draw::page::Fit::to_width_mm(&scene, mm);
            eprintln!(
                "pl: {}: {:.1} x {:.1} mm at final size",
                path.display(),
                fit.width_mm,
                fit.height_mm
            );
            if let Some(p) = journal {
                if fit.type_too_small(&p) {
                    eprintln!(
                        "pl: {}: smallest type is {:.1} pt, below {}'s {:.0} pt minimum",
                        path.display(),
                        fit.min_font_pt.unwrap_or(0.0),
                        p.name,
                        p.min_font_pt
                    );
                    eprintln!("     raise --font-size, drop labels, or use --column double");
                }
            }
        }

        // Helvetica is one of the fourteen fonts every PDF viewer provides, so
        // nothing is embedded -- at the cost of WinAnsi, which has no Greek.
        // Say which names lost characters rather than shipping a figure full of
        // question marks with nothing to explain them.
        if let Some(f) = &font {
            if !f.unencodable.is_empty() {
                eprintln!(
                    "pl: {}: {} name(s) hold characters Helvetica cannot show and were                      written with '?': {}",
                    path.display(),
                    f.unencodable.len(),
                    f.unencodable.join(", ")
                );
                eprintln!("     export SVG instead to keep them");
            }
        }

        // A map missing three labels looks exactly like a plasmid with three
        // fewer features, so say which ones went.
        if !drawn.labels_hidden.is_empty() {
            eprintln!(
                "pl: {}: {} label(s) did not fit and are not shown: {}{}",
                path.display(),
                drawn.labels_hidden.len(),
                drawn
                    .labels_hidden
                    .iter()
                    .take(5)
                    .cloned()
                    .collect::<Vec<_>>()
                    .join(", "),
                if drawn.labels_hidden.len() > 5 {
                    ", ..."
                } else {
                    ""
                }
            );
            eprintln!("     a larger --width/--height fits more of them");
        }
        // And which CUTTERS went, which is a different question from which labels
        // went and the one a reader planning a digest is asking. `labels_hidden`
        // is label TEXTS: a multi cutter dropped at five of its nine ticks is
        // named there five times while being plainly on the figure, so it answers
        // "is DraI on this map?" with "no, five times". `sites_hidden` is the
        // enzymes the filter admitted that appear nowhere.
        if !drawn.sites_hidden.is_empty() {
            eprintln!(
                "pl: {}: {} cutter(s) are on no label: {}{}",
                path.display(),
                drawn.sites_hidden.len(),
                drawn
                    .sites_hidden
                    .iter()
                    .take(8)
                    .cloned()
                    .collect::<Vec<_>>()
                    .join(", "),
                if drawn.sites_hidden.len() > 8 {
                    ", ..."
                } else {
                    ""
                }
            );
        }
        // A shortened label is not a hidden one and had no print site at all,
        // so the shortening happened silently in a figure headed for a journal.
        // `pCMV-WPRE` going out as `pCMV-WP...` is a different plasmid's name.
        if !drawn.labels_truncated.is_empty() {
            eprintln!(
                "pl: {}: {} label(s) were shortened with '...' to fit: {}{}",
                path.display(),
                drawn.labels_truncated.len(),
                drawn
                    .labels_truncated
                    .iter()
                    .take(5)
                    .cloned()
                    .collect::<Vec<_>>()
                    .join(", "),
                if drawn.labels_truncated.len() > 5 {
                    ", ..."
                } else {
                    ""
                }
            );
            eprintln!("     the SVG's <title> still carries each whole name");
        }
        // The molecule's own name is not a label and has its own field, but a
        // caption cut short on a printed figure is the same class of wrongness:
        // `NC_000913.3 Escherichia coli str. K-12...` is recognisable and
        // `pCMV-WP...` is a different plasmid.
        if drawn.title_truncated {
            eprintln!(
                "pl: {}: the caption was too wide for the ring and was shortened; \
                 the <title> carries the whole name",
                path.display()
            );
        }
        // Half a feature is a worse lie than no feature: a 101 bp arrow drawn
        // from one segment of `join(100..200,5000..6000)` is indistinguishable
        // from a real 101 bp feature of that name.
        if !drawn.partly_drawn.is_empty() {
            eprintln!(
                "pl: {}: {} feature(s) were drawn from only some of their segments: {}",
                path.display(),
                drawn.partly_drawn.len(),
                drawn
                    .partly_drawn
                    .iter()
                    .take(5)
                    .cloned()
                    .collect::<Vec<_>>()
                    .join(", ")
            );
        }
        if !drawn.malformed.is_empty() {
            eprintln!(
                "pl: {}: {} feature(s) have coordinates outside the molecule and are not drawn: {}",
                path.display(),
                drawn.malformed.len(),
                drawn.malformed.join(", ")
            );
        }

        if to_stdout {
            use std::io::Write;
            std::io::stdout()
                .write_all(&bytes)
                .map_err(|e| e.to_string())?;
            written += 1;
            continue;
        }

        let dir = destination_dir(path, &outdir);
        std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;

        let ext = if as_eps {
            "eps"
        } else if as_pdf {
            "pdf"
        } else if as_png {
            "png"
        } else {
            "svg"
        };
        let stem = genbank::locus_name(&title_of(path));
        let mut dest = dir.join(format!("{stem}.{ext}"));
        // The unsuffixed destination was cleared against every input before the
        // loop started; a suffixed one has to be cleared here.
        if claimed.contains(&dest) {
            let mut k = 2;
            loop {
                let candidate = dir.join(format!("{stem}-{k}.{ext}"));
                if !claimed.contains(&candidate)
                    && collides_with_input(&candidate, &a.files).is_none()
                {
                    dest = candidate;
                    break;
                }
                k += 1;
            }
            renamed += 1;
        }
        claimed.push(dest.clone());
        std::fs::write(&dest, &bytes).map_err(|e| format!("{}: {e}", dest.display()))?;

        println!(
            "{:>10} bp  {:>8}  {:>4} label  {}",
            mol.span(),
            mol.topology.as_str(),
            drawn.labels_placed,
            dest.display()
        );
        written += 1;
    }

    if !to_stdout {
        eprintln!("\nwrote {written} map(s)");
        if renamed > 0 {
            eprintln!(
                "{renamed} output name(s) were suffixed because inputs shared a basename -- \
                 nothing was overwritten"
            );
        }
    }
    Ok(())
}

/// Search one sequence for an IUPAC motif, on both strands.
///
/// The single-molecule form of the library search, and the way the differential
/// test reaches it: `reference/python/tests/xcheck_motif.py` drives this against
/// a regex built from Biopython's own IUPAC table. Before it existed, every
/// cross-check in this project used restriction sites — and every site in the
/// shipped table is a non-degenerate palindrome, so nothing compared a
/// degenerate pattern or a minus-strand hit against an outside implementation.
fn cmd_find_motif(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &["seq", "topology", "motif"], &["json"])?;

    // The pattern is the first bare word, or `--motif`.
    let pattern = match a.get("motif") {
        Some(p) => p.to_string(),
        None => a
            .files
            .first()
            .map(|p| p.to_string_lossy().to_string())
            .ok_or("no motif given")?,
    };
    let motif =
        pl_index::scan::Motif::new(&pattern).map_err(|e| format!("--motif {pattern:?}: {e}"))?;

    // `--topology` *overrides* what the file declared; it does not stand in for
    // it. This used to default to linear for a file as well as for `--seq`, so a
    // 42 bp GenBank record whose LOCUS line says `circular` and whose only EcoRI
    // site spans bases 40,41,42,1,2,3 printed "no hits" at exit 0 -- while `pl
    // info`, `pl digest`, `pl primers` and `pl find` on the same bytes all read
    // it as a circle and all found the site. `--seq` is bare bases and carries
    // no topology, so linear stays the default there and only there.
    let asked = match a.get("topology") {
        None => None,
        Some("circular") => Some(true),
        Some("linear") => Some(false),
        Some(other) => return Err(format!("--topology {other:?}: expected circular or linear")),
    };

    // `--seq` for a literal sequence; otherwise the remaining files, whose
    // first record is used.
    let (seq, circular, label) = match a.get("seq") {
        Some(s) => (
            s.as_bytes().to_vec(),
            asked.unwrap_or(false),
            "<--seq>".to_string(),
        ),
        None => {
            let path = a
                .files
                .get(if a.get("motif").is_some() { 0 } else { 1 })
                .ok_or("give a sequence with --seq, or a file")?;
            let data = read(path)?;
            let (mol, _, report) =
                load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
            note_first_record_only(&path.display().to_string(), &report, "searched");
            refuse_without_bases(&path.display().to_string(), &mol, "search")?;
            (
                mol.seq.clone(),
                asked.unwrap_or(mol.topology.is_circular()),
                path.display().to_string(),
            )
        }
    };

    let row = pl_index::Row {
        state: pl_index::State::Ok,
        topology: if circular {
            pl_index::Topology::Circular
        } else {
            pl_index::Topology::Linear
        },
        seq_off: 0,
        seq_bases: seq.len() as u64,
        length: seq.len() as u64,
        ..Default::default()
    };
    let packed = pl_index::nibble::pack(&seq);
    let hits = pl_index::scan::find_in_row(&motif, &packed, &row);

    if a.has("json") {
        let mut out = String::from("{\n");
        out.push_str(&format!("  \"motif\": {},\n", json_str(&motif.text)));
        out.push_str(&format!("  \"bp\": {},\n", seq.len()));
        out.push_str(&format!("  \"circular\": {circular},\n"));
        out.push_str(&format!("  \"palindromic\": {},\n", motif.palindromic));
        out.push_str("  \"hits\": [\n");
        for (i, h) in hits.iter().enumerate() {
            out.push_str(&format!(
                "    {{\"start\": {}, \"end\": {}, \"strand\": {}, \"wrapped\": {}}}{}\n",
                h.start,
                h.end,
                json_str(match h.strand {
                    pl_index::scan::Strand::Forward => "+",
                    pl_index::scan::Strand::Reverse => "-",
                    pl_index::scan::Strand::Both => "both",
                }),
                h.wrapped,
                if i + 1 == hits.len() { "" } else { "," }
            ));
        }
        out.push_str("  ]\n}\n");
        print!("{out}");
        return Ok(());
    }

    // The header states what was actually searched, so an empty result reads as
    // "searched and absent" rather than "did not search".
    println!(
        "{}  —  {label}, {} bp, {}",
        motif.describe(),
        seq.len(),
        if circular { "circular" } else { "linear" }
    );
    if hits.is_empty() {
        println!("\nno hits");
        return Ok(());
    }
    println!("\n{:>10}  {:>10}  {:>6}  bases", "start", "end", "strand");
    for h in &hits {
        let bases = pl_index::scan::hit_bases(&packed, &row, h, motif.len());
        println!(
            "{:>10}  {:>10}  {:>6}  {}{}",
            h.start,
            h.end,
            h.strand.as_str(),
            String::from_utf8_lossy(&bases),
            if h.wrapped {
                "   (wraps the origin)"
            } else {
                ""
            }
        );
    }
    println!("\n{} hit(s)", hits.len());
    Ok(())
}

/// Resolve where a root's index lives, honouring `--index-at`.
fn index_location(a: &Args, root: &Path) -> Result<PathBuf, String> {
    let dir = match a.get("index-at") {
        Some(d) => PathBuf::from(d),
        None => pl_scan::cache_dir()?,
    };
    Ok(pl_scan::index_path(&dir, root))
}

fn now_ns() -> u128 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0)
}

/// Read the existing index for a root, or `None`.
///
/// A stale or damaged index is **not** an error: the file is derived, so the
/// only right response is to say so on stderr and rebuild. A *newer* index is
/// the exception — acting on it would overwrite work this build cannot
/// reproduce.
fn previous_index(path: &Path) -> Result<Option<pl_index::codec::Library>, String> {
    match pl_scan::load(path) {
        Ok(v) => Ok(v),
        Err(e) if e.rebuildable() => {
            eprintln!("pl: {}: {e}", path.display());
            Ok(None)
        }
        Err(e) => Err(format!("{}: {e}", path.display())),
    }
}

fn scan_options(
    a: &Args,
    previous: Option<pl_index::codec::Library>,
) -> Result<pl_scan::ScanOptions, String> {
    let mut walk = pl_scan::WalkOptions {
        follow_links: a.has("follow-links"),
        ..Default::default()
    };
    // Refused, not shrugged off. This was `.and_then(|v| v.parse().ok())`, so an
    // unparseable value left `max_depth` at the default 32 and the run was
    // character-for-character identical to one with no `--max-depth` at all --
    // the only evidence a bound applied is the "scan incomplete: ... deeper than
    // --max-depth N" line, which never printed. `parse_args`' own rule is that a
    // typo which changes the answer must not be indistinguishable from the
    // answer, and every other numeric option here (`--min-aa`, `--agarose`,
    // `--seed`, `--mm`, ...) already refuses. It also catches `pl index root
    // --max-depth $DEPTH --rebuild` with `$DEPTH` unset, where `--rebuild` is
    // swallowed as the value and then discarded: both flags lost, exit 0. With
    // `--follow-links` the stake is larger than a wider walk -- `WalkOptions`
    // names `max_depth` the only thing standing between a link cycle and an
    // endless one.
    if let Some(v) = a.get("max-depth") {
        walk.max_depth = v
            .parse()
            .map_err(|_| format!("--max-depth {v:?}: expected a number"))?;
    }
    Ok(pl_scan::ScanOptions { walk, previous })
}

/// Print what a scan did. Never silent about what it could not do.
fn report_scan(root: &Path, r: &pl_scan::ScanReport) {
    if let Some(why) = &r.incomplete {
        eprintln!(
            "pl: scan incomplete: {why}\n    nothing was removed from the index — a folder that \
             became unreachable is not a folder whose files were deleted"
        );
    }
    for (path, err) in r.unreadable.iter().take(10) {
        eprintln!("pl: {path}: {err}");
    }
    if r.unreadable.len() > 10 {
        eprintln!("pl: ... and {} more unreadable", r.unreadable.len() - 10);
    }
    println!(
        "{}\n{:>8} files, {} records\n{:>8} parsed, {} reused, {} restamped, {} removed",
        root.display(),
        r.files_seen,
        r.records,
        r.parsed,
        r.reused,
        r.touched_only,
        r.removed
    );
}

/// Say how long a search over this library will take, when it is not instant.
///
/// Measured throughput is ~335 Mbase/s single-threaded, so the 100 ms that
/// makes a search box feel immediate is spent at roughly 33 Mbase. A real lab
/// drive comfortably exceeds that, and the user should learn it here rather
/// than by waiting for the first query.
fn report_size(lib: &pl_index::codec::Library) {
    println!("{:>8} bases indexed", lib.packed_bases);
    if lib.packed_bases > pl_scan::INTERACTIVE_BASES {
        eprintln!(
            "pl: {} bases indexed, so a motif search will take roughly {} ms.\n    \
             point 'pl index' at the folder your constructs are actually in if that matters.",
            lib.packed_bases,
            lib.packed_bases / 335_000
        );
    }
}

/// Everything `pl index --verify` prints below the folder name.
///
/// Pulled out of `cmd_index` because the verdict is the part that was wrong,
/// and a verdict that only exists inside a `println!` in the middle of an I/O
/// loop cannot be asserted on without a filesystem and a subprocess.
///
/// # The check that could not fail
///
/// The sentence "every stored hash still matches the bytes on disk" used to be
/// printed on `wrong.is_empty()` alone. `wrong` is empty when nothing
/// disagreed **and** when nothing was compared, and the two are not the same
/// claim: a folder holding a single file too large for `pl-scan`'s hash gate
/// indexes fine, stores an empty `content` for it, is skipped by the loop, and
/// was then told its hashes all match. Zero comparisons, a clean bill of
/// health, exit 0 -- on a library that is not empty. That is the shape this
/// audit round calls a check-that-cannot-fail, and the fix is not a better
/// message but a third outcome: `checked == 0` is *no answer*, not a pass.
///
/// So there are three verdicts, and `unhashed` is reported above all of them:
///
///   * something disagreed -- name the files, say how to rebuild;
///   * nothing was compared -- say exactly that, and say nothing about matching;
///   * comparisons happened and all agreed -- the reassurance, now earned.
///
/// The skipped rows are *named*, not just counted, because "3 file(s) carry no
/// stored hash" invites the reader to assume they are the three they expected;
/// the paths let them find the 64 MB FASTA. Truncated at 20 like the
/// disagreement list, for the same reason: a library whose every file is a
/// placeholder should not print ten thousand lines.
fn verify_verdict(checked: &[&str], unhashed: &[&str], wrong: &[String], root: &str) -> String {
    let mut out = format!("{} file(s) re-read\n", checked.len());
    if !unhashed.is_empty() {
        out.push_str(&format!(
            "{} file(s) carry no stored hash, so nothing was compared for them:\n",
            unhashed.len()
        ));
        for p in unhashed.iter().take(20) {
            out.push_str(&format!("  {p}\n"));
        }
        if unhashed.len() > 20 {
            out.push_str(&format!("  ... and {} more\n", unhashed.len() - 20));
        }
    }
    if !wrong.is_empty() {
        out.push_str(&format!(
            "{} file(s) changed without the index noticing:\n",
            wrong.len()
        ));
        for w in wrong.iter().take(20) {
            out.push_str(&format!("  {w}\n"));
        }
        out.push_str(&format!("run 'pl index {root} --rebuild'\n"));
    } else if checked.is_empty() {
        out.push_str("nothing in this index carries a hash to check\n");
    } else {
        out.push_str("every stored hash still matches the bytes on disk\n");
    }
    out
}

/// Build or refresh a folder's index.
fn cmd_index(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &["index-at", "max-depth"],
        &["rebuild", "verify", "follow-links"],
    )?;
    a.require_files()?;

    for root in &a.files {
        if !root.is_dir() {
            return Err(format!("{}: not a folder", root.display()));
        }
        let path = index_location(&a, root)?;
        let previous = if a.has("rebuild") {
            None
        } else {
            previous_index(&path)?
        };

        if a.has("verify") {
            // Re-read the files that stored a hash, and check it. That is what
            // makes the mtime shortcut a *checkable* limitation rather than a
            // theoretical one -- for the files it can check.
            //
            // NOT EVERY ROW CARRIES A HASH, and the loop below skips the ones
            // that do not: `pl-scan`'s size gate deliberately never hashes a
            // file past its cap, and a cloud placeholder that was never
            // downloaded has no bytes to hash, so `row.content` is empty for
            // both. Until 2026-08-13 they were skipped *silently*, under an
            // "every stored hash still matches the bytes on disk" printed
            // unconditionally on `wrong.is_empty()` -- so a folder holding one
            // 64 MB FASTA and nothing else printed "0 file(s) re-read" and then
            // that reassurance, at exit 0, from zero comparisons. The skipped
            // rows are now counted, named, and kept out of the verdict; see
            // [`verify_verdict`], which is where the wording lives.
            let Some(lib) = previous.as_ref() else {
                return Err(format!("{}: no index to verify", root.display()));
            };
            let mut checked: Vec<&str> = Vec::new();
            let mut unhashed: Vec<&str> = Vec::new();
            let mut wrong = Vec::new();
            for row in &lib.rows {
                if row.content.is_empty() {
                    if !unhashed.contains(&row.path.as_str()) {
                        unhashed.push(&row.path);
                    }
                    continue;
                }
                if checked.contains(&row.path.as_str()) {
                    continue;
                }
                checked.push(&row.path);
                match std::fs::read(pl_scan::abs(root, &row.path)) {
                    Ok(bytes) if pl_scan::content_id(&bytes) != row.content => {
                        wrong.push(row.path.clone())
                    }
                    Err(e) => wrong.push(format!("{} ({e})", row.path)),
                    _ => {}
                }
            }
            // One file can contribute a hashed row *and* an unhashed one -- the
            // hash is a fact about the file, but `content` is stamped per row --
            // and its bytes were re-read either way. Naming it as unchecked
            // would be its own false statement, so the checked set wins.
            unhashed.retain(|p| !checked.contains(p));

            println!("{}", root.display());
            print!(
                "{}",
                verify_verdict(&checked, &unhashed, &wrong, &root.display().to_string())
            );
            continue;
        }

        let (lib, report) = pl_scan::scan(root, now_ns(), &scan_options(&a, previous)?);
        report_scan(root, &report);
        report_size(&lib);
        pl_scan::save(&path, &lib).map_err(|e| e.to_string())?;
        println!("{:>8} {}", "index:", path.display());
    }
    Ok(())
}

/// Open a library, refreshing it first if the folder has moved on.
///
/// A stale answer to a search is a wrong answer, so the changed subset is always
/// re-read before answering — and the refresh is stated rather than hidden.
fn open_library(a: &Args, root: &Path) -> Result<(pl_index::codec::Library, bool), String> {
    if a.has("no-index") {
        let (lib, report) = pl_scan::scan(root, now_ns(), &scan_options(a, None)?);
        if let Some(why) = &report.incomplete {
            eprintln!("pl: scan incomplete: {why}");
        }
        return Ok((lib, false));
    }
    let path = index_location(a, root)?;
    let previous = previous_index(&path)?;
    let had_index = previous.is_some();
    let (lib, report) = pl_scan::scan(root, now_ns(), &scan_options(a, previous)?);

    if !had_index {
        eprintln!(
            "pl: no index for {}; scanned {} file(s). run 'pl index {}' to save it.",
            root.display(),
            report.files_seen,
            root.display()
        );
    } else if report.parsed > 0 || report.removed > 0 {
        eprintln!(
            "pl: {} file(s) changed since the index was built and were re-read{}",
            report.parsed,
            if report.removed > 0 {
                format!("; {} removed", report.removed)
            } else {
                String::new()
            }
        );
    }
    if let Some(why) = &report.incomplete {
        eprintln!("pl: scan incomplete: {why}; nothing was removed");
    }
    // Best-effort: a read-only cache directory answers from memory and says so
    // rather than failing the query.
    if had_index || report.files_seen > 0 {
        if let Err(e) = pl_scan::save(&path, &lib) {
            eprintln!("pl: could not save the index ({e}); answering from memory");
        }
    }
    Ok((lib, true))
}

/// One line of `pl find`'s text listing: the record, and what was found in it.
///
/// Two facts about a *record* got lost between the index and this row, and both
/// of them are the kind that make a result read as the opposite of what it is.
///
/// # The count is `hits_total`, not `hits.len()`
///
/// `query::run` caps *retention* at [`pl_index::query::MAX_RETAINED_HITS`]
/// across the whole result set, keeps counting past it, and records the true
/// per-record number in `Match::hits_total`. Its own doc says what printing the
/// other one amounts to: "A caller that prints `hits.len()` as 'the number of
/// sites' is printing a display artefact as a fact about a plasmid." This row
/// printed `hits.len()`.
///
/// Once the budget is spent the cap is 0, so later records come back with an
/// **empty** `hits` vec while `found` is still true.
/// `docs/AUDIT-2026-08-13-r2.md` measured that over 40 Mbase of random
/// sequence searched for `ATG`: three records an independent Biopython count
/// puts at about 62,000 start codons each were reported to a script as
/// `"hits": 0`, and a record's reported count became a function of which other
/// files happened to sit beside it in the folder. Two files are enough to see
/// it -- 1,000,000 `A` beside 1,000 `A`, `--motif A`, against the shipped
/// 0.10.1 binary -- and the contradiction then fits on one screen:
/// `{"path": "b_small.fa", ..., "hits": 0}` and a text row carrying no hit
/// clause at all, under `2 records matched, 1001000 hit(s) in total`.
///
/// So the count is `hits_total` and the coordinate list stays a list of what
/// was kept: `", ..."` is therefore decided by `hits_total`, and a record whose
/// coordinates were all dropped prints its count with no `at` clause rather
/// than an empty one. `cmd_find` prints one line about the dropped
/// coordinates when `Results::dropped_hits` is non-zero, the way it already
/// does for `--limit`.
///
/// # Which record, and its name
///
/// `pl-index` indexes per record on purpose -- `pl_index::Row`'s own doc: "a
/// 124-record `.gbk` is 124 rows" -- and the hit coordinates below are
/// **record-local**, offsets into the packed store from `row.seq_off`. This row
/// printed only `row.path`, so the two records of the shipped
/// `tests/library-fixture/multi.gb` produced lines identical up to the hit
/// list, each carrying coordinates measured from a different origin, and
/// `--text AmpR` printed the file twice while never showing the name it
/// matched. Both facts are indexed (`Row::record`, `Row::name`) and both
/// already reach `--json`.
///
/// The rest of the tool applies this rule everywhere else -- `pl find-motif`
/// prints "2 records in this file; only the first was searched", `pl info`
/// prints "records 2 in this file; showing the first", `convert` and `export`
/// refuse multi-record files outright -- which is what makes the omission a
/// defect rather than a preference. The suffix is `#N` with N **1-based**, and
/// absent for the first record, matching the Library tab
/// (`bins/pl-gui/src/main.rs`) so the two surfaces name a record the same way.
fn find_row(m: &pl_index::query::Match<'_>) -> String {
    let hits = if m.hits_total == 0 {
        String::new()
    } else if m.hits.is_empty() {
        // Counted, none kept. The old code took `hits.is_empty()` as "no sites"
        // and printed nothing at all here.
        format!(
            "  {} hit{}",
            m.hits_total,
            if m.hits_total == 1 { "" } else { "s" }
        )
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
            "  {} hit{} at {}{}",
            m.hits_total,
            if m.hits_total == 1 { "" } else { "s" },
            first.join(", "),
            if m.hits_total > first.len() as u64 {
                ", ..."
            } else {
                ""
            }
        )
    };
    let record = if m.row.record == 0 {
        String::new()
    } else {
        format!(" #{}", m.row.record + 1)
    };
    let name = if m.row.name.is_empty() {
        String::new()
    } else {
        format!("  {}", m.row.name)
    };
    format!(
        "{:>10} bp  {:>10}  {}{}{}{}",
        if m.row.length > 0 {
            m.row.length
        } else {
            m.row.declared_len
        },
        m.row.topology.as_str(),
        m.row.path,
        record,
        name,
        hits
    )
}

/// Search a library.
fn cmd_find(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &[
            "index-at",
            "max-depth",
            "motif",
            "enzyme",
            "text",
            "name",
            "topology",
            "state",
            "length",
            "features",
            "limit",
        ],
        &["absent", "no-index", "follow-links", "json"],
    )?;
    let root = a.files.first().ok_or("no folder given")?.clone();
    if !root.is_dir() {
        return Err(format!("{}: not a folder", root.display()));
    }
    // USAGE advertised `pl find <dir> [query] [filters]` and no query was ever
    // read: only `files[0]` is used, and `files[1..]` went nowhere. `pl find .
    // GAATTC` and `pl find . ZZZZZZ` -- the second not even valid IUPAC -- both
    // printed every record in the library and "1 record matched", so a search
    // written the way `pl find-motif <IUPAC> <file>` is written returned the
    // whole library as the answer, at exit 0. Refused rather than implemented:
    // `--motif` and `--enzyme` are the two ways to ask, they disagree about
    // which one a bare word would mean, and a wrong answer is worse than a
    // missing shorthand. The USAGE line no longer promises a positional query.
    if a.files.len() > 1 {
        return Err(format!(
            "pl find takes one folder and named filters, not a positional query -- {:?} was \
             read as neither and would have been dropped, leaving every record a match. \
             Use --motif {:?} for a sequence, --enzyme for a site, or --text/--name.",
            a.files[1].display(),
            a.files[1].display()
        ));
    }

    // The motif, from `--motif` or an enzyme's site.
    let motif = match (a.get("motif"), a.get("enzyme")) {
        (Some(_), Some(_)) => return Err("give --motif or --enzyme, not both".into()),
        (Some(m), None) => {
            Some(pl_index::scan::Motif::new(m).map_err(|e| format!("--motif {m:?}: {e}"))?)
        }
        (None, Some(name)) => {
            // Never fall through to treating the name as a motif: `--enzyme
            // BsaI` silently searching for the literal bases B-s-a-I would be
            // absurd.
            //
            // Both counts are computed, because the sentence that stood here was
            // hard-coded and every clause of it had gone false: it called the 58
            // entries "58 Type IIP enzymes" when 8 of them are Type IIS, and it
            // told anyone who mistyped any name at all that "there is no BsaI,
            // BsmBI, BbsI or SapI yet — use --motif GGTCTC to ask about the site
            // itself", while `--enzyme BsaI` resolved and searched, `pl digest
            // --enzyme BsaI` worked, and the whole `pl goldengate --enzyme BsaI`
            // verb shipped. The workaround it offered was not even a different
            // search: `--enzyme BsaI` hands `Motif::new` the same "GGTCTC".
            let e = pl_enzymes::by_name(name).ok_or_else(|| {
                let iis = pl_enzymes::ENZYMES
                    .iter()
                    .filter(|e| e.cuts_outside_site())
                    .count();
                format!(
                    "--enzyme {name:?}: not in the shipped table. {} enzymes are available, \
                     {iis} of them Type IIS; pl digest --enzyme lists them.",
                    pl_enzymes::ENZYMES.len()
                )
            })?;
            Some(pl_index::scan::Motif::new(e.site).map_err(|e| e.to_string())?)
        }
        (None, None) => None,
    };

    let range = |flag: &str| -> Result<(Option<u64>, Option<u64>), String> {
        let Some(v) = a.get(flag) else {
            return Ok((None, None));
        };
        let (lo, hi) = v.split_once("..").unwrap_or((v, v));
        let p = |s: &str| -> Result<Option<u64>, String> {
            if s.is_empty() {
                Ok(None)
            } else {
                s.parse()
                    .map(Some)
                    .map_err(|e| format!("--{flag} {v:?}: {e}"))
            }
        };
        Ok((p(lo)?, p(hi)?))
    };
    let (min_len, max_len) = range("length")?;
    let (min_f, max_f) = range("features")?;

    let filters = pl_index::query::Filters {
        topology: match a.get("topology") {
            Some(t) => Some(pl_index::Topology::from_name(t).ok_or_else(|| {
                format!("--topology {t:?}: expected circular, linear or undeclared")
            })?),
            None => None,
        },
        state: match a.get("state") {
            Some(s) => Some(
                pl_index::State::from_name(s)
                    .ok_or_else(|| format!("--state {s:?}: not a known state"))?,
            ),
            None => None,
        },
        min_len,
        max_len,
        min_features: min_f.map(|v| v as u32),
        max_features: max_f.map(|v| v as u32),
    };

    if a.has("absent") && motif.is_none() {
        return Err("--absent needs --motif or --enzyme: it inverts the sequence criteria".into());
    }

    let q = pl_index::query::Query {
        name: a.get("name").map(str::to_string),
        text: a.get("text").map(str::to_string),
        motif: motif.clone(),
        filters,
        absent: a.has("absent"),
    };

    let (lib, _) = open_library(&a, &root)?;
    let results = pl_index::query::run(&lib.rows, &lib.packed, &q);
    // Lenient on purpose, unlike `--max-depth` in `scan_options`, and the
    // asymmetry is the point rather than an oversight. `--max-depth` is the only
    // evidence that a walk was bounded, so a value that fails to parse erases the
    // fact that anything was skipped. `--limit` is a display cap over a result
    // set whose true size is stated either way -- the text path prints "showing
    // N of M matching records" below, and `--json` emits `matched` from the full
    // set, separately from the `matches` array -- so a bad value can only show
    // more rows than asked for, never hide a record behind a claim that it is
    // not there.
    let limit: usize = a.get("limit").and_then(|v| v.parse().ok()).unwrap_or(200);

    if a.has("json") {
        let mut out = String::from("{\n  \"matches\": [\n");
        for (i, m) in results.matches.iter().take(limit).enumerate() {
            out.push_str(&format!(
                "    {{\"path\": {}, \"record\": {}, \"name\": {}, \"length\": {}, \
                 \"topology\": {}, \"state\": {}, \"hits\": {}}}{}\n",
                json_str(&m.row.path),
                m.row.record,
                json_str(&m.row.name),
                m.row.length,
                json_str(m.row.topology.as_str()),
                json_str(m.row.state.as_str()),
                // `hits_total`, never the length of the retained vector. See
                // [`find_row`]: that vector is a memory bound and the count is
                // a fact about a plasmid, and this is the field a script reads.
                m.hits_total,
                if i + 1 == results.matches.len().min(limit) {
                    ""
                } else {
                    ","
                }
            ));
        }
        out.push_str(&format!(
            "  ],\n  \"matched\": {},\n  \"total_hits\": {},\n  \"searched\": {},\n  \"total\": {}\n}}\n",
            results.matches.len(),
            results.total_hits,
            results.coverage.searched,
            results.coverage.total
        ));
        print!("{out}");
        return Ok(());
    }

    // The header says what was actually searched, so an empty result reads as
    // "searched and absent" rather than "did not search".
    if let Some(m) = &motif {
        println!(
            "{}{}",
            m.describe(),
            if q.absent {
                "  —  showing records WITHOUT it"
            } else {
                ""
            }
        );
        println!();
    }

    for m in results.matches.iter().take(limit) {
        println!("{}", find_row(m));
    }

    println!();
    if results.matches.len() > limit {
        println!(
            "showing {limit} of {} matching records — raise --limit to see the rest",
            results.matches.len()
        );
    }
    // The same disclosure `--limit` gets, for the other prefix. `--limit` hides
    // whole records and says so; the retention bound hides *coordinates inside*
    // a record and said nothing at all, so a row reading "62,757 hits at 12+,
    // 19-, ..." could be showing four of them or none. The counts above are
    // exact either way -- that is what `hits_total` is for -- so this line is
    // about the positions only. Zero for every query anyone runs on purpose.
    if results.dropped_hits > 0 {
        println!(
            "{} hit coordinate(s) were counted but not kept, so the positions above are a \
             prefix — the counts are exact",
            results.dropped_hits
        );
    }
    println!(
        "{} record{} matched{}",
        results.matches.len(),
        if results.matches.len() == 1 { "" } else { "s" },
        if results.total_hits > 0 {
            format!(", {} hit(s) in total", results.total_hits)
        } else {
            String::new()
        }
    );
    if motif.is_some() {
        println!("---\n{}", results.coverage.describe());
    }
    Ok(())
}

/// What is indexed, and what could not be.
fn cmd_library(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &["index-at", "max-depth"],
        &["problems", "no-index", "follow-links", "json"],
    )?;
    let root = a.files.first().ok_or("no folder given")?.clone();
    if !root.is_dir() {
        return Err(format!("{}: not a folder", root.display()));
    }
    let (lib, _) = open_library(&a, &root)?;

    if a.has("problems") {
        let problems: Vec<&pl_index::Row> = lib
            .rows
            .iter()
            .filter(|r| !r.state.searchable() || !r.problem.is_empty())
            .collect();
        // An empty list says so out loud. Printing nothing is
        // indistinguishable from not having looked.
        if problems.is_empty() {
            println!("0 problems across {} record(s)", lib.rows.len());
            return Ok(());
        }
        for r in &problems {
            println!(
                "{:>20}  {}{}",
                r.state.as_str(),
                r.path,
                if r.problem.is_empty() {
                    String::new()
                } else {
                    format!("  —  {}", r.problem)
                }
            );
        }
        println!("\n{} of {} record(s)", problems.len(), lib.rows.len());
        return Ok(());
    }

    let mut counts: Vec<(&str, usize)> = Vec::new();
    for r in &lib.rows {
        match counts.iter_mut().find(|(s, _)| *s == r.state.as_str()) {
            Some((_, n)) => *n += 1,
            None => counts.push((r.state.as_str(), 1)),
        }
    }
    counts.sort_unstable();

    if a.has("json") {
        let mut out = format!(
            "{{\n  \"root\": {},\n  \"records\": {},\n  \"bases\": {},\n  \"complete\": {},\n  \"states\": {{\n",
            json_str(&lib.root),
            lib.rows.len(),
            lib.packed_bases,
            lib.complete
        );
        for (i, (s, n)) in counts.iter().enumerate() {
            out.push_str(&format!(
                "    {}: {n}{}\n",
                json_str(s),
                if i + 1 == counts.len() { "" } else { "," }
            ));
        }
        out.push_str("  }\n}\n");
        print!("{out}");
        return Ok(());
    }

    println!("{}", lib.root);
    println!("{:>10} record(s)", lib.rows.len());
    println!("{:>10} base(s) indexed", lib.packed_bases);
    if !lib.complete {
        println!("           the last scan did not finish; nothing was removed");
    }
    for (s, n) in &counts {
        println!("{n:>10} {s}");
    }
    Ok(())
}

/// Melting temperature for one or more oligos.
///
/// Reports a Tm and, separately, annealing advice per polymerase -- never a Tm
/// with a buffer correction folded in, because a number like that can never be
/// explained when it differs from another tool's.
fn cmd_tm(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &["table", "na", "oligo", "salt"], &["json"])?;

    let mut m = match a.get("table").unwrap_or("1998") {
        "1998" => pl_thermo::Method::default(),
        "2004" => pl_thermo::Method::santalucia_2004(),
        other => return Err(format!("--table {other:?}: expected 1998 or 2004")),
    };
    if let Some(v) = a.get("na") {
        m.na_molar = v.parse::<f64>().map_err(|e| format!("--na: {e}"))? * 1e-3;
    }
    if let Some(v) = a.get("oligo") {
        m.oligo_molar = v.parse::<f64>().map_err(|e| format!("--oligo: {e}"))? * 1e-9;
    }
    m.salt = match a.get("salt").unwrap_or("santalucia") {
        "santalucia" => pl_thermo::SaltCorrection::SantaLucia1998,
        "schildkraut" => pl_thermo::SaltCorrection::SchildkrautLifson,
        "none" => pl_thermo::SaltCorrection::None,
        other => {
            return Err(format!(
                "--salt {other:?}: expected santalucia, schildkraut or none"
            ))
        }
    };

    // Oligos come from the command line, or one per line on stdin.
    let mut seqs: Vec<String> = a
        .files
        .iter()
        .map(|p| p.to_string_lossy().to_string())
        .collect();
    if seqs.is_empty() {
        let mut buf = String::new();
        std::io::Read::read_to_string(&mut std::io::stdin(), &mut buf)
            .map_err(|e| e.to_string())?;
        seqs = buf
            .lines()
            .map(str::trim)
            .filter(|l| !l.is_empty())
            .map(str::to_string)
            .collect();
    }
    if seqs.is_empty() {
        return Err("give one or more oligos, or pipe them in one per line".into());
    }

    if a.has("json") {
        for s in &seqs {
            println!("{}", pl_thermo::tm_report_line(s, &m));
        }
        return Ok(());
    }

    println!("{}", m.describe());
    println!();
    println!("{:>8}  {:>6}  {:>9}  {:>9}  oligo", "Tm", "GC%", "dH", "dS");
    let mut tms = Vec::new();
    // Counted, not cleared.
    //
    // The Err arm used to call `tms.clear()`, so a failure suppressed the advice
    // only when it was the *last* oligo: later successes repopulated the vector
    // and the "lowest Tm" was then minimised over the post-failure subset alone.
    // `pl tm ATATATATATATATAT GGGGNGGGG GGGGGGCCGGGGCCGGGG` printed a 17.8C row
    // and then advised "from the lowest Tm (69.2C)" with Phusion Ta 72C -- 50C
    // above where the AT-rich primer anneals, and contradicting a number two
    // lines above it. Deleting the middle oligo gave the correct 17.8C basis.
    let mut unevaluated = 0usize;
    for s in &seqs {
        match pl_thermo::tm(s.as_bytes(), &m) {
            Ok(t) => {
                // The length rides along with the Tm because the vendor rule
                // printed two lines below has a length clause in it, and
                // discarding the length made that clause unenforceable — see
                // the `anneal_sized` call. `s.len()` is a sound base count:
                // `pl_thermo::tm` returns `Ok` only after checking every
                // ASCII-uppercased byte is A, C, G or T, so no multi-byte
                // character can be in here.
                tms.push((t.tm, s.len()));
                println!(
                    "{:>7.1}C  {:>5.1}%  {:>9.1}  {:>9.1}  {}{}",
                    t.tm,
                    t.gc_percent,
                    t.dh,
                    t.ds,
                    s,
                    if t.self_complementary {
                        "   (self-complementary)"
                    } else {
                        ""
                    }
                );
            }
            Err(e) => {
                unevaluated += 1;
                println!(
                    "{:>8}  {:>6}  {:>9}  {:>9}  {s}  --  {e}",
                    "-", "-", "-", "-"
                );
            }
        }
    }

    // An oligo with no Tm is a hole in the set, and the lowest Tm of a set with
    // a hole in it is unknown. Withheld rather than guessed, and said out loud:
    // a missing paragraph is easy to miss, and this one decides a thermocycler
    // setting.
    if unevaluated > 0 {
        println!(
            "
no annealing advice: {unevaluated} of {} oligo(s) could not be evaluated, so the lowest Tm of \
this set is unknown. Fix or drop them and run it again.",
            seqs.len()
        );
        return Ok(());
    }

    // Annealing advice, separately and per polymerase, exactly as the plan
    // insists: a Tm is a property of a duplex, a Ta is protocol advice.
    if !tms.is_empty() {
        // Which oligo produced the minimum, not just the value. A fold to the
        // bare `f64` threw the length away one line before the rule that needs
        // it, so `pl tm ATTTAGGTGACACTATAG` — the 18 nt SP6 primer, Tm 38.9C —
        // advised "Phusion 42C" on the same printed line as the rule reserving
        // that +3 for primers over 20 nt. The tie-break on length matches
        // `anneal_sized`'s own documented rule: equal Tms pick the shorter
        // primer, which is the cooler and therefore safer answer.
        let &(low, low_nt) = tms
            .iter()
            .min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)))
            .expect("non-empty");
        println!(
            "
annealing advice, from the lowest Tm ({low:.1}C):"
        );
        for p in pl_thermo::POLYMERASES {
            let (lo, hi) = pl_thermo::anneal_sized((low, low_nt), None, p);
            let range = if (lo - hi).abs() < 0.01 {
                format!("{lo:.0}C")
            } else {
                format!("{lo:.0}-{hi:.0}C")
            };
            println!("{:>10}  {range:<10}  {}", p.name, p.note);
        }
        println!(
            "
this is advice, not a measurement; the Tm above is the measurement"
        );
    }
    Ok(())
}

/// Check a Golden Gate overhang set, or the one a file would produce.
///
/// Reports the faults that can be found from the overhangs alone, and says
/// plainly that it is not reporting a fidelity percentage — the measured
/// ligation rates that would justify one are not shipped.
fn cmd_goldengate(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &["enzyme"], &["json"])?;

    // Either bare overhangs on the command line, or a file plus --enzyme.
    let mut overhangs: Vec<pl_clone::goldengate::Overhang> = Vec::new();
    let source;

    let bare: Vec<String> = a
        .files
        .iter()
        .map(|p| p.to_string_lossy().to_string())
        .filter(|s| !s.is_empty() && s.bytes().all(|b| pl_core::iupac::code_mask(b) != 0))
        .collect();

    if let Some(name) = a.get("enzyme") {
        let e = pl_enzymes::by_name(name)
            .ok_or_else(|| format!("--enzyme {name:?}: not in the shipped table"))?;
        if !e.cuts_outside_site() {
            return Err(format!(
                "{} is not a Type IIS enzyme: it cuts inside its own site, so every                  fragment gets the same ends and there is no overhang set to check",
                e.name
            ));
        }
        let path = a
            .files
            .iter()
            .find(|p| p.exists())
            .ok_or("give a file to digest with --enzyme")?;
        let data = read(path)?;
        let (mol, _, report) =
            load_with_report(&data).map_err(|f| format!("{}: {f}", path.display()))?;
        note_first_record_only(&path.display().to_string(), &report, "digested");
        refuse_without_bases(
            &path.display().to_string(),
            &mol,
            "digest, and so no overhang set to check",
        )?;
        let seq = String::from_utf8_lossy(&mol.seq).to_string();
        // `try_cut`, so a refusal names its own reason. `cut` returns an empty
        // Vec for a molecule that is not DNA, which then fell through to the
        // empty-overhang guard below and blamed the enzyme: a file carrying one
        // stray non-ASCII byte was told "BsaI leaves no overhang here -- 0
        // fragment(s)" about a digest that never ran at all. `CutError::NotDna`
        // names the offending character instead.
        let frags = pl_clone::try_cut(&pl_clone::Dseq::new(&seq, mol.topology.is_circular()), e)
            .map_err(|err| format!("{}: {err}", path.display()))?;
        for f in &frags {
            if let Some(o) = pl_clone::goldengate::left_overhang(f) {
                overhangs.push(o);
            }
        }
        // `check(&[])` has an early return for the empty slice, so a digest that
        // recovered no overhang at all came back with no faults and
        // `"usable": true` -- a clean bill of health for a junction set that was
        // never examined. Reproduced two ways: a file with no site for the
        // enzyme, and audit #42's own fixture `AAAAAAAAAAAAGGTCTCAC`, a linear
        // part whose BsaI site sits too close to the end for the overhang to
        // form, which after #43 stopped being cut at all and so stopped
        // reaching the Fault::Incompatible that #42 added. The printed
        // "-> 1 fragment(s)" does not distinguish the two cases -- a circular
        // molecule with one genuine BsaI junction prints exactly the same line
        // -- and `--json` never emits the fragment count at all. Refused rather
        // than noted, because exit 1 is the only channel a `--json` consumer
        // can see.
        if overhangs.is_empty() {
            return Err(format!(
                "{}: {} leaves no overhang here -- {} fragment(s), none of them with a \
                 four-base end this could check. There is no set to report on, and an empty \
                 set passes every structural check by default.",
                path.display(),
                e.name,
                frags.len()
            ));
        }
        source = format!(
            "{} cut with {} -> {} fragment(s)",
            path.display(),
            e.name,
            frags.len()
        );
    } else {
        if bare.is_empty() {
            return Err("give overhangs (e.g. AATG GCTT CAGG) or a file with --enzyme".into());
        }
        for b in &bare {
            overhangs.push(pl_clone::goldengate::Overhang {
                bases: b.to_ascii_uppercase().into_bytes(),
                five_prime: true,
            });
        }
        source = format!("{} overhang(s) given", overhangs.len());
    }

    let report = pl_clone::goldengate::check(&overhangs);

    if a.has("json") {
        let mut out = String::from(
            "{
  \"overhangs\": [",
        );
        for (i, o) in report.overhangs.iter().enumerate() {
            out.push_str(&format!("{}{}", if i > 0 { ", " } else { "" }, json_str(o)));
        }
        out.push_str(
            "],
  \"faults\": [
",
        );
        for (i, f) in report.faults.iter().enumerate() {
            out.push_str(&format!(
                "    {{\"fatal\": {}, \"detail\": {}}}{}
",
                f.is_fatal(),
                json_str(&f.to_string()),
                if i + 1 == report.faults.len() {
                    ""
                } else {
                    ","
                }
            ));
        }
        out.push_str(&format!(
            "  ],
  \"usable\": {}
}}
",
            report.is_usable()
        ));
        print!("{out}");
        return Ok(());
    }

    println!("{source}");
    println!("{}", report.overhangs.join("  "));
    println!();
    if report.faults.is_empty() {
        println!("no structural fault found");
    } else {
        for f in &report.faults {
            println!("{}  {f}", if f.is_fatal() { "STOPS  " } else { "reduces" });
        }
        println!();
        println!(
            "{}",
            if report.is_usable() {
                "the assembly should still give the intended construct, with a wrong minor product"
            } else {
                "this set will not give one construct"
            }
        );
    }
    println!(
        "
{}",
        report.caveat()
    );
    Ok(())
}

/// Which cut ends can be ligated together.
///
/// The question behind "the polylinker has no `BglII` site, can I use the
/// `BamHI` one?", and behind every subcloning that joins two different digests.
/// With one enzyme it lists the interchangeable ones; with two or more it
/// answers for each pair and prints the junction, because whether the seam can
/// be cut open again usually decides which pairing to use.
fn cmd_ends(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &[], &[])?;
    let names: Vec<String> = a
        .files
        .iter()
        .map(|p| p.to_string_lossy().to_string())
        .filter(|s| !s.is_empty())
        .collect();
    if names.is_empty() {
        return Err("name at least one enzyme: pl ends BamHI [BglII ...]".into());
    }
    let mut es: Vec<&'static pl_enzymes::Enzyme> = Vec::new();
    for n in &names {
        es.push(pl_enzymes::by_name(n).ok_or_else(|| format!("{n:?}: not in the shipped table"))?);
    }

    let describe = |e: &pl_enzymes::Enzyme| -> String {
        let kind = if e.is_blunt() {
            "blunt".to_string()
        } else {
            let side = if e.is_five_prime_overhang() {
                "5'"
            } else {
                "3'"
            };
            match e.overhang_seq() {
                Some(s) => format!("{side} {s}"),
                // Not "unknown": the enzyme fixes the LENGTH and not the bases,
                // and that distinction is the whole of Golden Gate.
                None => format!("{side} {} bases, set by the insert", e.overhang_len()),
            }
        };
        format!("{} ({})  {}", e.name, e.site, kind)
    };

    for e in &es {
        println!("{}", describe(e));
    }

    if es.len() == 1 {
        let e = es[0];
        let mut others: Vec<&str> = e
            .partners()
            .iter()
            .map(|p| p.name)
            .filter(|n| *n != e.name)
            .collect();
        others.sort_unstable();
        println!();
        if e.overhang_seq().is_none() {
            println!(
                "  {} cuts outside its own site, so its ends are whatever the DNA\n  \
                 has there. Two {} fragments ligate only when their overhangs match;\n  \
                 use `pl goldengate` to check a set of them.",
                e.name, e.name
            );
        } else if others.is_empty() {
            println!("  nothing else in the table leaves a compatible end.");
        } else {
            println!("  interchangeable with: {}", others.join(", "));
            println!();
            for o in &others {
                let o = pl_enzymes::by_name(o).expect("named from the table");
                if let Some(j) = e.junction(o) {
                    let recut: Vec<&str> = pl_enzymes::ENZYMES
                        .iter()
                        .filter(|x| {
                            !pl_enzymes::cut_positions(j.as_bytes(), pl_core::Topology::Linear, x)
                                .is_empty()
                        })
                        .map(|x| x.name)
                        .collect();
                    let note = if recut.is_empty() {
                        "cut by nothing in the table".to_string()
                    } else {
                        format!("still cut by {}", recut.join(", "))
                    };
                    println!("    {} + {}  ->  {}   {}", e.name, o.name, j, note);
                }
            }
        }
        return Ok(());
    }

    println!();
    for (i, x) in es.iter().enumerate() {
        for y in es.iter().skip(i + 1) {
            let verdict = match x.ligates_with(y) {
                pl_enzymes::Compatibility::Always => "yes".to_string(),
                pl_enzymes::Compatibility::Never => {
                    if x.ovhg.signum() != y.ovhg.signum() {
                        "no -- opposite kinds of end".to_string()
                    } else if x.overhang_len() != y.overhang_len() {
                        "no -- overhangs are different lengths".to_string()
                    } else {
                        "no -- the overhangs cannot agree".to_string()
                    }
                }
                pl_enzymes::Compatibility::Sequence => {
                    "only sometimes -- an overhang here is set by the DNA".to_string()
                }
            };
            match x.junction(y) {
                Some(j) => println!("  {} + {}: {}   junction {}", x.name, y.name, verdict, j),
                None => println!("  {} + {}: {}", x.name, y.name, verdict),
            }
        }
    }
    Ok(())
}

/// Every source behind the compiled-in feature database, and what each one is
/// licensed under -- and, since 2026-09-03, the two font faces this binary
/// links, in the block [`font_notice`] appends.
///
/// The (source, licence) → field-count table IS computed, from the provenance
/// rows the binary carries, so a source that gains rows changes the counts.
/// **The attribution block below it is not**: it is a hand-written literal, and
/// a source added to `features/provenance.tsv` gains no attribution paragraph
/// until somebody writes one here. That is a real gap and it is stated rather
/// than papered over, because the doc that used to sit here claimed the
/// opposite — "generated from the parameters the code actually uses rather than
/// written out, so a changed default changes the text" — over a function that
/// also had nothing to do with the two sentences of primer prose above it.
/// Those belonged to [`cmd_primers`] and [`cmd_methods`] and have gone back.
///
/// The full notice, including the per-family Rfam credit table and the list of
/// sources deliberately not used, is `features/NOTICE`; this prints the subset
/// that has to travel inside the executable.
///
/// # The fonts, since 2026-09-03
///
/// `pl export --png` fills glyph outlines from [`pl_draw::font::REGULAR`] and
/// [`pl_draw::font::BOLD`]: 825,168 bytes of Liberation Sans under SIL OFL 1.1,
/// and the only font data in this binary. OFL clause 2 lets an Apache-2.0
/// executable carry the face on condition that "each copy contains the above
/// copyright notice and this license", and a user handed the bare executable
/// has neither `NOTICE.txt` nor `licences/` beside it. NOTICE's "HOW THE
/// OBLIGATION TRAVELS" paragraph carried that as the last clause still owed
/// from 2026-08-04 until this block was added; see [`font_notice`].
fn cmd_licences(args: &[String]) -> Result<(), String> {
    // An empty vocabulary, which is how a verb that takes no options REFUSES
    // one rather than ignoring it. This function bound `_args` and never
    // looked until 2026-09-03, so `pl licences --json` printed the licence
    // text and exited 0 -- while `pl methods --json` and `pl ends --json`,
    // which do call this, refused. USAGE's GLOBAL entry says every verb not on
    // its list refuses `--json`; this is one of the two verbs that made that
    // sentence false.
    parse_args(args, &[], &[])?;
    let (db, errs) = pl_features::Db::builtin();
    // If the compiled-in table did not load cleanly, say so rather than
    // printing an attribution table computed from a partial parse.
    for e in &errs {
        eprintln!("warning: {} line {}: {}", e.file, e.line, e.problem);
    }
    println!(
        "Polylinker {} - annotation data and embedded fonts: sources, licences and attribution\n",
        env!("CARGO_PKG_VERSION")
    );
    println!(
        "The feature database (release {}) is compiled into this program: {} record(s),\n\
         {} per-field provenance row(s). A single record legitimately mixes licences,\n\
         which is why provenance is recorded per field rather than per row.\n",
        db.version,
        db.records.len(),
        db.provenance.len()
    );

    let mut by_source: BTreeMap<(String, String), usize> = BTreeMap::new();
    for p in &db.provenance {
        *by_source
            .entry((p.source_db.clone(), p.licence.clone()))
            .or_insert(0) += 1;
    }
    println!("  {:<16} {:<36} FIELDS", "SOURCE", "LICENCE");
    for ((source, licence), n) in &by_source {
        println!("  {source:<16} {licence:<36} {n}");
    }

    println!(
        "
ATTRIBUTION

  UniProt data are (c) 2002-2024 UniProt Consortium, used under CC BY 4.0
  (https://creativecommons.org/licenses/by/4.0/). Changes were made: entries
  were resolved to a verified coding sequence and reduced to the fields above.

  Courtesy of the U.S. National Library of Medicine.
  NCBI's Disclaimer and Copyright notice:
  https://www.ncbi.nlm.nih.gov/home/about/policies/

  Nucleotide sequences come from INSDC records and carry a credit expectation to
  the original submitters; each record's accession is in its provenance row.
  ENA and Rfam are services of EMBL-EBI. Rfam is CC0 1.0, with per-family
  primary-source credit carried in each record's notes.

  The residue strings of the designed peptide parts are read out of deposited
  polymer entities of the PDB archive, which the wwPDB Usage Policy places under
  CC0 1.0 (https://www.wwpdb.org/about/usage-policies). Attribution to the
  original depositors is encouraged rather than required; each record's
  provenance row names the exact entity its residues were located in.

  This dataset is a dated snapshot and does not reflect the most current data
  available from NLM.

  The full notice, including the per-family credit table and the statement of
  changes, is features/NOTICE in the source distribution."
    );

    let reviewed = db.reviewed().records.len();
    println!(
        "
SIGN-OFF: {reviewed} of {} record(s) have been reviewed by a named curator.
`pl annotate` searches only reviewed records unless you pass --include-proposed.",
        db.records.len()
    );
    print!("{}", font_notice());
    Ok(())
}

/// The font block of `pl licences`: what NOTICE's "Fonts embedded in the
/// SHIPPED BINARY" section says about the faces THIS executable links, and no
/// others. The app's ten are its own Help page's business; `pl` links exactly
/// the two Liberation faces `pl export --png` fills outlines from, and a block
/// naming faces a binary does not carry would be NOTICE's "seven faces" error
/// in the other direction.
///
/// Byte counts and digests are computed from [`pl_draw::font::REGULAR`] and
/// [`pl_draw::font::BOLD`] rather than written out, so what prints is a
/// property of the bytes in this process: a face swapped without updating
/// NOTICE prints a digest NOTICE does not contain, and
/// `the_font_block_records_the_faces_this_binary_links` is the join. The
/// version, holders and Reserved Font Name are literals, as the attribution
/// block above is -- the reader in `pl_draw::font` parses no `name` table, and
/// a parser written for a notice would be a parser nothing else checks.
fn font_notice() -> String {
    use pl_draw::font::{BOLD, OFL, REGULAR};
    let total = pl_draw::commas((REGULAR.len() + BOLD.len()) as u64);
    let regular_len = pl_draw::commas(REGULAR.len() as u64);
    let bold_len = pl_draw::commas(BOLD.len() as u64);
    let regular_sha = pl_core::sha256::sha256_hex(REGULAR);
    let bold_sha = pl_core::sha256::sha256_hex(BOLD);
    format!(
        "
FONTS EMBEDDED IN THIS PROGRAM

  Two faces, {total} bytes, reached only by `pl export --png`, which fills
  glyph outlines from them. They are the only font data in this executable.

  Liberation Sans          {regular_len} bytes   typeface 2.1.5
    sha256  {regular_sha}
  Liberation Sans Bold     {bold_len} bytes   typeface 2.1.5
    sha256  {bold_sha}
    Both digests are computed from the bytes linked into this program. NOTICE
    (NOTICE.txt beside this program in a release; NOTICE in the source
    distribution) records the same two, checked against the upstream release
    liberation-fonts-ttf-2.1.5.tar.gz. If they differ, a face was replaced.

  SIL OPEN FONT LICENSE 1.1. Clause 2 permits the Original Version to be
  bundled with any software \"provided that each copy contains the above
  copyright notice and this license\", which is why both follow here, and why
  the faces are not subsetted: Liberation is a Reserved Font Name, and a
  subset is a Modified Version that may not carry it.
    Digitized data copyright (c) 2010 Google Corporation.
    Copyright (c) 2012 Red Hat, Inc.
    Reserved Font Name: \"Liberation\" (and Arimo, Tinos, Cousine)
    Designer: Steve Matteson. Manufacturer: Ascender Corporation.
    Named in acknowledgement, which OFL clause 4 permits and distinguishes
    from promotion or endorsement.

  The licence text, whole. It also ships as licences/Liberation-OFL.txt in a
  release and is crates/pl-draw/fonts/Liberation-OFL.txt in the source.

{OFL}"
    )
}

/// `pl update` — ask the release page what the current version is, and, unless
/// `--check`, download that release and verify its signature.
///
/// # This function is the whole network surface of `pl`
///
/// Everything reaching `pl_update` is spelled `pl_update::` here rather than
/// imported at the top of the file, and that is not a style preference. An
/// import would put the crate's name in one place and its uses in twenty
/// others; written this way, `grep pl_update bins/pl/src/main.rs` returns every
/// line in this binary that can open a socket, and they are all in this
/// function. `tests/cli.rs`'s `only_the_update_verb_can_reach_the_network`
/// turns that from a habit into a test.
///
/// # How the four requirements of `docs/RELEASING.md` are met from here
///
/// 1. **Nothing without being asked, each time.** A subcommand is the strongest
///    available form of this. The request happens because a person typed
///    `update`; the process then exits. There is no configuration that makes a
///    later run check, no remembered "last checked", and no state on disk at
///    all — so there is no run of `pl` in which a check happens and the argv
///    does not say so.
/// 2. **A signature, not a checksum.** `fetch_and_verify` does that one layer
///    down, before the artifact is so much as requested. Nothing here can
///    weaken it: the only way to get a `VerifiedManifest` is its one
///    constructor.
/// 3. **The key is compiled in.** `pl_update::RELEASE_PUBLIC_KEY`, in the
///    binary that would be replaced.
/// 4. **It never replaces a running binary.** This prints a path. There is no
///    branch below that runs the file, copies it anywhere, or offers to.
///
/// # Why an available update is exit 0
///
/// The tempting alternative is to exit non-zero when a newer release exists, so
/// a script can branch on it. It is refused because this file has exactly one
/// meaning for a non-zero exit — `main` prints `pl: {e}` to stderr for it — and
/// "your software is up to date, but not the newest" is not an error. A user
/// who ran `pl update --check` and got a failure exit with an advisory message
/// would reasonably conclude something broke. Scripts read the text.
fn cmd_update(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &["to"], &["check"])?;
    // A stray positional here is always a mistake, and an ignored one would be
    // the exact defect finding 62 is about: `pl update ~/Downloads` would
    // silently write to the current directory instead, and say it had succeeded.
    if let Some(stray) = a.files.first() {
        return Err(format!(
            "update takes no file arguments, and got '{}'. \
             To choose where the download goes, use --to {}",
            stray.display(),
            stray.display()
        ));
    }

    let fetch = pl_update::Curl::default();

    // One request, for a few hundred bytes of text. Its answer is a CLAIM by
    // whoever is answering on that hostname and is treated as one: the only
    // thing it is trusted to do is be three integers, and the download below
    // re-fetches and verifies rather than believing this.
    let checked = pl_update::check(&fetch).map_err(|e| e.to_string())?;

    if !checked.update_available() {
        println!(
            "pl {} is current. The release page offers {}.",
            checked.current, checked.offered
        );
        return Ok(());
    }

    println!(
        "A newer release is available: {} (this is pl {}).",
        checked.offered, checked.current
    );

    if a.has("check") {
        println!(
            "Nothing was downloaded. Run `pl update` to fetch and verify it, or take it\n\
             yourself from {}",
            pl_update::RELEASE_BASE_URL
        );
        return Ok(());
    }

    // Where the file lands. The current directory by default because it is the
    // one location a person running a command line has already chosen and can
    // predict; `pl_update` refuses this binary's own directory, so running `pl`
    // from its install folder is an error that says so rather than a download
    // placed next to the thing it would replace.
    let into = match a.get("to") {
        Some(dir) => PathBuf::from(dir),
        None => std::env::current_dir()
            .map_err(|e| format!("could not read the current directory: {e}"))?,
    };

    let handoff =
        pl_update::fetch_and_verify(&fetch, checked.offered, &into).map_err(|e| e.to_string())?;

    // Past this line the bytes on disk are the ones the release key signed a
    // digest for. Everything below is printing.
    println!();
    println!("Verified and saved:");
    println!("  {}", handoff.path.display());
    println!("  sha256 {}", handoff.sha256_hex);
    println!(
        "  signed by the release key compiled into this pl ({})",
        pl_update::RELEASE_PUBLIC_KEY_HEX
    );
    println!();
    match handoff.kind {
        pl_update::Kind::Installer => println!(
            "Run it when you are ready. Polylinker has not installed anything and has not\n\
             changed the copy you are running."
        ),
        pl_update::Kind::Archive => println!(
            "Unpack it when you are ready. Polylinker has not installed anything and has not\n\
             changed the copy you are running. On macOS, the release notes say what to do\n\
             about com.apple.quarantine."
        ),
    }
    Ok(())
}

/// The paragraph a user pastes into a paper, for one operation or for all of
/// them.
///
/// Generated from the parameters the code actually uses rather than written
/// out, so a changed default changes the text. Prose in a manual drifts from
/// the code the first time a constant moves, and the drift is invisible: the
/// sentence still reads correctly and is no longer true. (This is where those
/// two sentences belong; they had been sitting on `cmd_licences`, whose
/// attribution block is the one place in this file that *is* written out.)
///
/// The topic list comes from `pl_doc::TOPICS` rather than from a list here, for
/// the same reason.
fn cmd_methods(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &[], &[])?;
    let names: Vec<String> = a.files.iter().map(|p| p.display().to_string()).collect();

    if names.is_empty() {
        println!(
            "Polylinker {} — what each operation does, and what it does not
",
            env!("CARGO_PKG_VERSION")
        );
        for t in pl_doc::TOPICS {
            println!("  {:<12} {}", t.name, t.title);
            for line in wrap(pl_doc::help(*t), 66) {
                println!("               {line}");
            }
            println!();
        }
        println!("  pl methods <topic>   the full text, for a methods section");
        return Ok(());
    }

    for (i, name) in names.iter().enumerate() {
        let t = pl_doc::topic(name).ok_or_else(|| {
            format!(
                "unknown topic {name:?}: try one of {}",
                pl_doc::TOPICS
                    .iter()
                    .map(|t| t.name)
                    .collect::<Vec<_>>()
                    .join(", ")
            )
        })?;
        if i > 0 {
            println!();
        }
        println!(
            "{}
{}
",
            t.title,
            "-".repeat(t.title.len())
        );
        for para in pl_doc::methods(t).split(
            "

",
        ) {
            for line in wrap(para, 78) {
                println!("{line}");
            }
            println!();
        }
    }
    Ok(())
}

/// Wrap on whitespace, collapsing the runs that come from a Rust string
/// continuation. Nothing clever: a methods paragraph is prose.
fn wrap(s: &str, width: usize) -> Vec<String> {
    let mut out = Vec::new();
    let mut line = String::new();
    for word in s.split_whitespace() {
        if !line.is_empty() && line.len() + 1 + word.len() > width {
            out.push(std::mem::take(&mut line));
        }
        if !line.is_empty() {
            line.push(' ');
        }
        line.push_str(word);
    }
    if !line.is_empty() {
        out.push(line);
    }
    out
}

fn cmd_gel(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &[
            "cut", "lane", "agarose", "ladder", "band-mm", "run-mm", "svg",
        ],
        &[],
    )?;
    a.require_files()?;

    let mut conditions = pl_gel::Conditions::default();
    if let Some(v) = a.get("agarose") {
        conditions.agarose_percent = v
            .trim_end_matches('%')
            .parse()
            .ok()
            .filter(|x: &f64| (0.3..=4.0).contains(x))
            .ok_or_else(|| format!("--agarose {v:?}: expected 0.3 to 4"))?;
    }
    if let Some(v) = a.get("run-mm") {
        conditions.run_mm = v
            .parse()
            .ok()
            .filter(|x: &f64| (10.0..=400.0).contains(x))
            .ok_or_else(|| format!("--run-mm {v:?}: expected 10 to 400"))?;
    }
    if let Some(v) = a.get("band-mm") {
        conditions.band_mm = v
            .parse()
            .ok()
            .filter(|x: &f64| (0.1..=20.0).contains(x))
            .ok_or_else(|| format!("--band-mm {v:?}: expected 0.1 to 20"))?;
    }

    let ladder_name: &str = a.get("ladder").map_or("1kb", |s| s);
    let ladder = pl_gel::ladder(ladder_name).ok_or_else(|| {
        format!(
            "--ladder {ladder_name:?}: known ladders are {}",
            pl_gel::LADDERS
                .iter()
                .map(|l| l.name)
                .collect::<Vec<_>>()
                .join(", ")
        )
    })?;

    // One lane per --lane, plus one lane for all the --cut enzymes together.
    // They go in the same tube, so their cuts merge: running each separately
    // and stacking the results is a different experiment.
    let mut lane_specs: Vec<Vec<String>> = a
        .get_all("lane")
        .iter()
        .map(|s| s.split('+').map(|e| e.trim().to_string()).collect())
        .collect();
    let cuts: Vec<String> = a.get_all("cut").iter().map(|s| s.to_string()).collect();
    if !cuts.is_empty() {
        lane_specs.push(cuts);
    }
    if lane_specs.is_empty() {
        return Err("give --cut <ENZYME> (repeatable) or --lane <A+B>".into());
    }

    let gel = pl_gel::Gel::modelled(conditions);
    // Two inputs sharing a file stem must not silently overwrite each other.
    let mut claimed: Vec<PathBuf> = Vec::new();
    let mut renamed = 0usize;
    for path in &a.files {
        let data = read(path)?;
        let (mol, _, report) =
            load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
        note_first_record_only(&path.display().to_string(), &report, "run on the gel");
        refuse_without_bases(&path.display().to_string(), &mol, "digest and run")?;

        let mut lanes = vec![pl_gel::render::Lane {
            label: format!("{} ladder", ladder.name),
            sim: gel.run(ladder.sizes),
            is_ladder: true,
        }];
        let mut uncut = true;
        // The lanes whose tube holds an intact circle, named so the notes below
        // and the SVG's own caption can say why they are blank.
        let mut intact_circles: Vec<String> = Vec::new();
        for spec in &lane_specs {
            let mut positions = Vec::new();
            for name in spec {
                let e =
                    pl_enzymes::by_name(name).ok_or_else(|| format!("unknown enzyme {name:?}"))?;
                let cuts = pl_enzymes::cut_positions(&mol.seq, mol.topology, e);
                if !cuts.is_empty() {
                    uncut = false;
                }
                positions.extend(cuts);
            }
            positions.sort_unstable();
            positions.dedup();
            // THE APP AND THE TERMINAL MUST DRAW THE SAME TUBE. `pl gel
            // demo-construct.gb --lane PacI` printed `34.1 mm 3180` and drew a
            // band for an enzyme with no site in that plasmid, because
            // `fragments_from_cuts(&[], len, Circular)` returns one fragment of
            // the contour length. The GUI had the rule and this did not; it now
            // lives in `pl_gel` so every caller inherits it.
            let label = spec.join("+");
            let frags = if pl_gel::uncut_circle(positions.len(), mol.topology.is_circular()) {
                intact_circles.push(label.clone());
                Vec::new()
            } else {
                pl_enzymes::fragments_from_cuts(&positions, mol.len(), mol.topology)
            };
            lanes.push(pl_gel::render::Lane {
                label,
                sim: gel.run(&frags),
                is_ladder: false,
            });
        }

        println!(
            "{}  {} bp {}   {}% agarose, {} ladder",
            path.display(),
            mol.len(),
            mol.topology.as_str(),
            conditions.agarose_percent,
            ladder.name
        );
        for lane in lanes.iter().filter(|l| !l.is_ladder) {
            println!("\n  {}", lane.label);
            if lane.sim.groups.is_empty() && lane.sim.bands.is_empty() {
                println!("    no fragments");
            }
            for g in &lane.sim.groups {
                println!(
                    "    {:>6.1} mm  {}{}",
                    g.mm,
                    g.sizes
                        .iter()
                        .map(u64::to_string)
                        .collect::<Vec<_>>()
                        .join(" / "),
                    if g.is_merged() {
                        "   one band — these will not separate"
                    } else {
                        ""
                    }
                );
            }
            for bp in lane.sim.too_large() {
                println!("        --      {bp}   too large for this gel to place");
            }
            for bp in lane.sim.too_small() {
                println!("        --      {bp}   too small for this gel to place");
            }
            let merged: usize = lane.sim.merged().iter().map(|g| g.sizes.len()).sum();
            if merged > 0 {
                println!(
                    "    {} fragment(s) hide in {} band(s)",
                    merged,
                    lane.sim.merged().len()
                );
            }
        }
        if uncut {
            println!("\n  none of these enzymes cuts this molecule");
        }
        // The caveat, then whatever else qualifies this picture. Both go into
        // the SVG below as one note, so a file that leaves this machine carries
        // the same qualifications the terminal printed.
        let mut note = lanes[1].sim.caveat();
        for label in &intact_circles {
            note.push(' ');
            note.push_str(&pl_gel::uncut_circle_note(label));
        }
        println!("\n  {note}");

        if let Some(out) = a.get("svg") {
            // The caveat goes INTO the file, not only onto stdout. A modelled
            // gel that leaves this machine with nothing saying it is modelled
            // is a picture somebody will size an unknown band off, and there
            // is no terminal beside it to check against.
            let scene = pl_gel::render::to_scene(
                &lanes,
                &pl_gel::render::Options {
                    note: Some(note.clone()),
                    ..Default::default()
                },
                &title_of(path),
            );
            let desired = if a.files.len() > 1 {
                std::path::PathBuf::from(out).with_file_name(format!(
                    "{}.svg",
                    path.file_stem().unwrap_or_default().to_string_lossy()
                ))
            } else {
                std::path::PathBuf::from(out)
            };
            let out = claim_output(desired, path, &mut claimed, &mut renamed)?;
            std::fs::write(&out, pl_draw::svg_of(&scene).as_bytes())
                .map_err(|e| format!("{}: {e}", out.display()))?;
            println!("  -> {}", out.display());
        }
        println!();
    }
    Ok(())
}

fn cmd_annotate(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &["min-identity", "min-coverage", "code"],
        &[
            "db",
            "include-proposed",
            "no-protein",
            "fragments",
            "genbank",
        ],
    )?;

    let (all, errors) = pl_features::Db::builtin();
    for e in &errors {
        eprintln!("pl: {}:{}: {}", e.file, e.line, e.problem);
    }
    let counts = all.review_counts();
    let n_reviewed = all.reviewed().records.len();

    if a.has("db") {
        println!("feature database {}\n", all.version);
        for (status, n) in &counts {
            println!("  {:>4}  {}", n, status.as_str());
        }
        println!(
            "\n  {} record(s), {n_reviewed} of them shippable",
            all.records.len()
        );
        if n_reviewed == 0 {
            println!(
                "\n  Nothing here ships as signed off: either no human has checked a row\n  \
                 against its cited accession, or a signature compiled into this binary\n  \
                 failed to apply (the loader said why above) and its row is withheld.\n  \
                 Writing a gene's name onto a map is an assertion, so the default finds\n  \
                 nothing until a curator's signature is in force."
            );
        }
        return Ok(());
    }
    a.require_files()?;

    // The default searches only reviewed rows. This comment said "which today
    // means nothing at all" from 2026-07-27 until 2026-09-03, and was true for
    // one day: features/SIGNOFF.tsv was signed on 2026-07-28, and the shipped
    // default has searched every signed row since. How many that is belongs to
    // `pl annotate --db` and `Db::review_counts`, not to a comment -- the
    // rustdoc on `Db::builtin` and SIGNOFF.tsv's own preamble each record the
    // same sentence going stale in the same direction, and this was the copy
    // nobody re-read.
    //
    // The empty-set branches (below, and under --db above) are a defence, not
    // the expected case. The sign-off table is compiled in, and every way a
    // signature can fail to apply -- a bad header, a lapsed digest, a curator
    // mismatch -- ends in `proposed`, never in a dropped row; `reviewed()` also
    // withholds a signed row whose source has not cleared the licence gate, so
    // `n_reviewed` can sit below the `reviewed` count that --db prints. A
    // binary built from a broken table therefore searches nothing, and
    // printing "no features found" over it would be true and useless, so the
    // reason is printed instead, under the loader's own messages on stderr.
    let proposed = a.has("include-proposed");
    let db = if proposed {
        all.clone()
    } else {
        all.reviewed()
    };

    let fraction = |flag: &str| -> Result<Option<f64>, String> {
        match a.get(flag) {
            None => Ok(None),
            Some(v) => v
                .parse::<f64>()
                .ok()
                .filter(|x| (0.0..=1.0).contains(x))
                .map(Some)
                .ok_or_else(|| format!("--{flag} {v:?}: expected 0 to 1")),
        }
    };
    let mut config = pl_features::annotate::Config::default();
    if let Some(x) = fraction("min-identity")? {
        config.min_identity = x;
    }
    if let Some(x) = fraction("min-coverage")? {
        config.min_coverage = x;
    }
    config.protein = !a.has("no-protein");
    // The genetic code, exposed because it is no longer cosmetic. It decides
    // which codons open a reading frame, and the fusion rule admits a peptide
    // tag only inside one -- so a user annotating a eukaryotic construct can
    // ask for table 1's three initiators instead of table 11's seven, and a
    // user with a mitochondrial or ciliate construct can have the right stops.
    if let Some(v) = a.get("code") {
        let n: u8 = v
            .parse()
            .map_err(|_| format!("--code {v:?}: expected a GenBank transl_table number"))?;
        config.code = pl_core::translate::table(n).ok_or_else(|| {
            format!(
                "--code {n}: not an NCBI translation table. Known: {}",
                pl_core::translate::all_tables()
                    .map(|c| c.id.to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            )
        })?;
    }

    if db.records.is_empty() {
        println!(
            "no records to search: {} of {} rows are reviewed\n",
            n_reviewed,
            all.records.len()
        );
        if proposed {
            // Reachable only when the compiled-in table has no rows at all;
            // telling this user to pass the flag they just passed would be
            // wrong.
            println!(
                "  The features table compiled into this binary has no rows at all, so\n  \
                 there is nothing to search even with --include-proposed."
            );
        } else {
            println!(
                "  Every row in the shipped database is withheld from the default: either\n  \
                 no human has signed it off, or the sign-off compiled into this binary\n  \
                 failed to apply (the loader said why above). Pass --include-proposed to\n  \
                 search it anyway, and treat anything it finds as a suggestion to check."
            );
        }
        return Ok(());
    }

    let annotator = pl_features::annotate::Annotator::new(&db, config);
    let unseedable = annotator.unseedable();
    if !unseedable.is_empty() {
        eprintln!(
            "pl: {} record(s) are too short to seed and cannot be found: {}",
            unseedable.len(),
            unseedable
                .iter()
                .map(|r| r.name.as_str())
                .collect::<Vec<_>>()
                .join(", ")
        );
    }

    for path in &a.files {
        let data = read(path)?;
        let (mol, _, report) =
            load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
        note_first_record_only(&path.display().to_string(), &report, "annotated");
        refuse_without_bases(&path.display().to_string(), &mol, "annotate")?;
        let found = annotator.annotate(&mol);
        let shown: Vec<&pl_features::annotate::Annotation> = found
            .iter()
            .filter(|f| a.has("fragments") || !f.is_fragment)
            .collect();

        if a.has("genbank") {
            let mut out = mol.clone();
            for f in &shown {
                // The whole body of this loop used to be written out here, and
                // it is `pl_features::annotate::to_feature` now for one reason:
                // the desktop application acquired an Accept button for the
                // same annotations and has to write the same provenance note.
                // Two copies of that string is two strings, and the note is the
                // only record a reader has of where a name on their map came
                // from. `to_feature`'s own doc carries the argument; nothing
                // about the output moved.
                out.features.push(pl_features::annotate::to_feature(&db, f));
            }
            // `write_reporting`, not `write`: the plain wrapper drops the
            // writer's `Vec<String>` of items it could not carry, and this verb
            // is one of the four call sites audit #77 recorded as still doing
            // that. Both of the reader's channels are said here too — a
            // `misc_feature join(1..10,J00194.1:200..300)` was written as
            // `misc_feature 1..10`, claiming 10 bp where the source claimed 111,
            // and a `gap(unk100)` feature disappeared, with empty stderr and
            // exit 0. `pl convert <f> --to genbank --stdout` emits a
            // byte-identical record and reported all four; only this verb was
            // silent.
            let (text, cost) = pl_fileio::genbank::write_reporting(&out, &title_of(path), today());
            note_output_losses(
                &path.display().to_string(),
                "gb",
                &cost.absent,
                &cost.reduced,
                &report,
                &out,
                true,
            );
            print!("{text}");
            continue;
        }

        println!(
            "{}  {} bp {}",
            path.display(),
            mol.seq.len(),
            if mol.topology.is_circular() {
                "circular"
            } else {
                "linear"
            }
        );
        if shown.is_empty() {
            println!("  nothing found");
            // Bounded, because the unbounded reading is the wrong one. Until the
            // table was signed off on 2026-07-28 an empty result carried the
            // "no rows are reviewed" notice and could not be mistaken for a
            // statement about the molecule; now that it can, say what was
            // actually searched. 89 records is not the set of features that
            // exist, and a user who reads "nothing found" as "no features here"
            // has been misled by us, not by their plasmid.
            println!(
                "  ({} curated record(s) searched; this database is not \
                 comprehensive)",
                db.records.len()
            );
        }
        for f in &shown {
            let r = &db.records[f.record];
            println!(
                "  {:>7}..{:<7} {} {:<14} {:>5.1}% id  {:>4.0}% cov{}{}{}",
                f.start,
                f.end,
                if f.strand == pl_core::Strand::Reverse {
                    "-"
                } else {
                    "+"
                },
                r.name,
                f.identity * 100.0,
                f.coverage * 100.0,
                if f.is_fragment { "  fragment" } else { "" },
                if f.via_protein { "  via protein" } else { "" },
                if f.wraps_origin {
                    "  crosses origin"
                } else {
                    ""
                },
            );
            // Why a peptide part was called at all. Without this line the
            // fusion rule is correct and inexplicable: ORF display is a
            // separate feature, so a user sees a FLAG tag appear with no
            // visible protein under it and no way to check the reasoning.
            // SOURCING.md §3's stated differentiator is "a hit plus how we
            // found it", and this is the how.
            if let Some(o) = f.fusion_orf {
                println!(
                    "                              in frame with a {} aa ORF at {}..{} {}",
                    o.aa_len,
                    o.start,
                    o.end,
                    if o.strand == pl_core::Strand::Reverse {
                        "-"
                    } else {
                        "+"
                    },
                );
            }
        }
        if proposed && !shown.is_empty() {
            println!(
                "\n  These come from unreviewed rows. Check each against its source\n  \
                 before putting a name on a map: `pl annotate --db` lists the state."
            );
        }
        println!();
    }
    Ok(())
}

/// One read as `pl sanger` compares it: a label, the basecaller's bases, the
/// quality values, and **why** those values are empty when they are.
///
/// The last field is the whole reason this is a struct and not the tuple it
/// used to be. `pl sanger` parses each `.ab1` into a `pl_abif::Trace`, copies
/// three things out of it and drops the `Trace` on the floor — which put
/// `Trace::quality_was_dropped` out of scope at the one place its answer was
/// needed. See [`quality_absence`] for what that cost.
struct SangerRead {
    name: String,
    seq: Vec<u8>,
    qual: Vec<u8>,
    /// `qual` is empty *and the file had qualities we could not read*.
    quality_dropped: bool,
}

impl SangerRead {
    fn from_trace(name: String, t: &pl_abif::Trace) -> SangerRead {
        SangerRead {
            name,
            seq: t.sequence.clone(),
            qual: t.quality.clone(),
            quality_dropped: t.quality_was_dropped(),
        }
    }
}

/// The one sentence `pl` may print about a read whose quality values are empty.
///
/// `pl_abif::Trace::quality` comes back empty for two different reasons, and
/// they are not interchangeable: the file genuinely carries no `PCON2`, or
/// `PCON2` is in the directory and its payload lies outside the file. `pl-abif`
/// built [`pl_abif::Trace::quality_was_dropped`] specifically to separate them,
/// and says so where a caller will read it: "announcing 'no quality values in
/// this file' about a file that has them is simply false."
///
/// Both CLI arms formed that sentence from emptiness alone, so a damaged
/// `.ab1` printed output byte-identical to a control whose `PCON2` is genuinely
/// absent — and the two lead somewhere different. "The facility sent no quality
/// scores" is ordinary, believable and nothing to act on; "this file is
/// damaged" is the remedy the software already knew about and was hiding. The
/// Sanger side then reports every difference at
/// [`pl_sanger::Confidence::Unknown`], which errs conservative, so nothing here
/// produces a wrong base — it produces a user who re-sequences nothing because
/// they were told the read is simply unscored.
///
/// The wording matches `bins/pl-gui/src/reads.rs`, the one caller that already
/// obeyed the rule, so the two surfaces say the same thing about the same file.
fn quality_absence(dropped: bool) -> &'static str {
    if dropped {
        "the quality values in this file could not be read"
    } else {
        "no quality values in this file"
    }
}

/// The trailing note on one line of `pl sanger`'s difference list.
///
/// [`pl_sanger::Confidence::Unknown`] means this position carried no Phred
/// score, which is the same fork [`quality_absence`] documents one line at a
/// time: with a dropped `PCON2` the score exists and was lost, so "no quality"
/// is as false here as it is in the header, and a reader scanning a column of
/// `Q?  no quality` would carry the wrong conclusion away even after the
/// header told them the truth.
fn confidence_note(c: pl_sanger::Confidence, dropped: bool) -> &'static str {
    match c {
        pl_sanger::Confidence::High => "",
        pl_sanger::Confidence::Low => "  low confidence",
        pl_sanger::Confidence::Unknown if dropped => "  quality unreadable",
        pl_sanger::Confidence::Unknown => "  no quality",
    }
}

fn cmd_sanger(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &["ref", "ref-seq", "read", "min-quality", "table"],
        &["circular", "all", "json"],
    )?;

    let mut p = pl_sanger::Params::default();
    if let Some(v) = a.get("min-quality") {
        p.min_quality = v
            .parse()
            .map_err(|_| format!("--min-quality {v:?}: expected 0 to 93"))?;
    }

    // The reference MOLECULE is kept, not just its bases: its CDS annotations
    // are what turn `1432 C>T` into an answer about a protein. `--ref-seq`
    // carries no annotations, so that path reports bases only -- a real
    // difference in what can be said, not a degraded version of it.
    let (reference, circular, ref_label, ref_mol) = match a.get("ref-seq") {
        Some(s) => (
            s.as_bytes().to_vec(),
            a.has("circular"),
            "<--ref-seq>".into(),
            None,
        ),
        None => {
            let path = a.get("ref").ok_or("give --ref <file> or --ref-seq")?;
            let path = std::path::PathBuf::from(path);
            let data = read(&path)?;
            let (mol, _, report) =
                load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
            note_first_record_only(
                &path.display().to_string(),
                &report,
                "used as the reference",
            );
            (
                mol.seq.clone(),
                mol.topology.is_circular(),
                path.display().to_string(),
                Some(mol),
            )
        }
    };

    let table: u8 = match a.get("table") {
        Some(v) => v.parse().map_err(|e| format!("--table: {e}"))?,
        None => 11,
    };
    let fallback = pl_core::translate::table(table)
        .ok_or_else(|| format!("--table {table}: not an NCBI genetic code"))?;

    // Reads: either sequences on the command line or chromatograms on disk.
    let mut reads: Vec<SangerRead> = Vec::new();
    for s in a.get_all("read") {
        reads.push(SangerRead {
            name: format!("<--read {}nt>", s.len()),
            seq: s.as_bytes().to_vec(),
            qual: vec![],
            // Bases typed on the command line have no file behind them, so
            // there is nothing that could have been lost.
            quality_dropped: false,
        });
    }
    for path in &a.files {
        let data = read(path)?;
        let t = pl_abif::parse(&data).map_err(|e| format!("{}: {e}", path.display()))?;
        reads.push(SangerRead::from_trace(
            path.file_name()
                .map(|f| f.to_string_lossy().to_string())
                .unwrap_or_default(),
            &t,
        ));
    }
    if reads.is_empty() {
        return Err("give a .ab1 file, or --read".into());
    }

    if a.has("json") {
        println!("{{\n  \"reads\": [");
        for (i, rd) in reads.iter().enumerate() {
            let comma = if i + 1 == reads.len() { "" } else { "," };
            match pl_sanger::compare(&rd.seq, &rd.qual, &reference, circular, &p) {
                None => println!(
                    "    {{\"name\": {}, \"placed\": false}}{comma}",
                    json_str(&rd.name)
                ),
                Some(r) => {
                    print!(
                        "    {{\"name\": {}, \"placed\": true, \"reversed\": {}, \"wrapped\": {}, \"score\": {}, \"ref_start\": {}, \"ref_end\": {}, \"identity\": {:.6}, \"differences\": [",
                        json_str(&rd.name),
                        r.reversed,
                        r.wrapped,
                        r.alignment.score,
                        r.alignment.ref_start,
                        r.alignment.ref_end,
                        r.identity
                    );
                    for (k, d) in r.discrepancies.iter().enumerate() {
                        print!(
                            "{}{{\"ref_pos\": {}, \"read_pos\": {}, \"kind\": {}, \"ref\": {}, \"read\": {}, \"quality\": {}}}",
                            if k == 0 { "" } else { ", " },
                            d.ref_pos,
                            d.read_pos,
                            json_str(match d.kind {
                                pl_sanger::Op::Mismatch => "mismatch",
                                pl_sanger::Op::Insertion => "insertion",
                                pl_sanger::Op::Deletion => "deletion",
                                pl_sanger::Op::Match => "match",
                            }),
                            json_str(&(d.ref_base as char).to_string()),
                            json_str(&(d.read_base as char).to_string()),
                            match d.quality {
                                Some(q) => q.to_string(),
                                None => "null".into(),
                            }
                        );
                    }
                    print!("], \"coding\": [");
                    if let Some(mol) = &ref_mol {
                        let changes =
                            pl_sanger::consequence::merge(&r.discrepancies, reference.len() as u64);
                        for (k, v) in pl_sanger::consequence::effects(mol, &changes, fallback)
                            .iter()
                            .enumerate()
                        {
                            print!(
                                "{}{{\"cds\": {}, \"effect\": {}, \"damaging\": {}, \"residue\": {}, \"bases\": {}}}",
                                if k == 0 { "" } else { ", " },
                                json_str(&v.cds),
                                json_str(v.effect.as_str()),
                                v.effect.is_damaging(),
                                match v.first_changed {
                                    Some(x) => x.to_string(),
                                    None => "null".into(),
                                },
                                v.bases
                            );
                        }
                    }
                    println!("]}}{comma}");
                }
            }
        }
        println!("  ]\n}}");
        return Ok(());
    }

    println!(
        "reference {ref_label}, {} bp {}\n",
        reference.len(),
        if circular { "circular" } else { "linear" }
    );

    let mut worst = 0usize;
    // A read that could not be placed is not a difference.
    //
    // `worst += 1` in this arm shared the accumulator with the discrepancy
    // count below, so the closing line reported a base difference for a read
    // where zero bases were ever compared: one perfect read plus one unplaced
    // read printed "no difference worth acting on" and then "1 difference(s)
    // not dismissible at Q20 across 2 read(s)", which reads as a mutation in
    // the clone. The --json path of this same function has always reported
    // these honestly as {"placed": false} with no differences.
    let mut unplaced = 0usize;
    for rd in &reads {
        let r = match pl_sanger::compare(&rd.seq, &rd.qual, &reference, circular, &p) {
            Some(r) => r,
            None => {
                println!("{}: could not be placed on this reference", rd.name);
                unplaced += 1;
                continue;
            }
        };
        // Unknown counts here too: a read with no scores to weigh gives no
        // grounds to dismiss anything.
        let high = r.count(pl_sanger::Confidence::High) + r.count(pl_sanger::Confidence::Unknown);
        worst += high;
        println!(
            "{}  {} nt, {} strand, covers {}..{}{}  {:.2}% identity",
            rd.name,
            rd.seq.len(),
            if r.reversed { "reverse" } else { "forward" },
            r.covered.0,
            r.covered.1,
            if r.wrapped { " (crosses origin)" } else { "" },
            r.identity * 100.0
        );
        match r.reliable {
            Some((s, e)) => println!("  basecaller stands behind read bases {s}..{e}"),
            // Which of the two things emptiness means is decided by the file,
            // not by the emptiness: see [`quality_absence`].
            None if rd.qual.is_empty() => println!("  {}", quality_absence(rd.quality_dropped)),
            None => println!("  no stretch of this read is reliable"),
        }

        // High-confidence first and always; the rest only on request. Both
        // counts are printed either way, so nothing is hidden by the default.
        let show: Vec<&pl_sanger::Discrepancy> = r
            .discrepancies
            .iter()
            .filter(|d| a.has("all") || d.confidence != pl_sanger::Confidence::Low)
            .collect();
        for d in &show {
            println!(
                "  {:>8}  ref {} -> read {}   {}{}",
                d.ref_pos,
                d.ref_base as char,
                d.read_base as char,
                match d.quality {
                    Some(q) => format!("Q{q}"),
                    None => "Q?".into(),
                },
                confidence_note(d.confidence, rd.quality_dropped)
            );
        }

        // What those bases do to the proteins, which is the question they are
        // a proxy for. Runs are merged first, because a thirty-base deletion
        // is one event; a run is then dropped on the same grounds the base
        // list drops one, so the two cannot disagree about what is worth
        // acting on.
        if let Some(mol) = &ref_mol {
            let changes: Vec<pl_sanger::consequence::Change> =
                pl_sanger::consequence::merge(&r.discrepancies, reference.len() as u64)
                    .into_iter()
                    .filter(|c| a.has("all") || c.confidence != pl_sanger::Confidence::Low)
                    .collect();
            for v in pl_sanger::consequence::effects(mol, &changes, fallback) {
                println!("  → {}: {}", v.cds, v.describe());
            }
        }

        let low = r.count(pl_sanger::Confidence::Low);
        if r.clean() {
            println!("  no difference worth acting on");
        }
        if low > 0 && !a.has("all") {
            println!("  {low} more below Q{} — see --all", p.min_quality);
        }
        println!();
    }

    if worst > 0 {
        println!(
            "{worst} difference(s) not dismissible at Q{} across {} read(s)",
            p.min_quality,
            reads.len() - unplaced
        );
    }
    if unplaced > 0 {
        println!(
            "{unplaced} read(s) could not be placed on this reference; no bases were compared for \
             {}",
            if unplaced == 1 { "it" } else { "them" }
        );
    }
    Ok(())
}

/// `kind`, `reference → query` and the size, for one merged change.
fn diff_line(c: &pl_sanger::consequence::Change) -> String {
    let show = |b: &[u8]| -> String {
        if b.is_empty() {
            "–".into()
        } else if b.len() <= 12 {
            // Upper case for display only. The bases are carried through from
            // the file, and GenBank writes its sequence in lower case, so an
            // untouched run reads as `acc` where every other sequence this
            // tool prints is upper case.
            String::from_utf8_lossy(&b.to_ascii_uppercase()).into_owned()
        } else {
            format!(
                "{}…{} ({} bp)",
                String::from_utf8_lossy(&b[..5].to_ascii_uppercase()),
                String::from_utf8_lossy(&b[b.len() - 3..].to_ascii_uppercase()),
                b.len()
            )
        }
    };
    let kind = match c.kind {
        pl_sanger::Op::Mismatch if c.reference.len() == 1 => "substitution".to_string(),
        pl_sanger::Op::Mismatch => format!("{} substitutions", c.reference.len()),
        pl_sanger::Op::Deletion => format!("deletion, {} bp", c.reference.len()),
        pl_sanger::Op::Insertion => format!("insertion, {} bp", c.query.len()),
        pl_sanger::Op::Match => "match".to_string(),
    };
    format!(
        "{:>9}  {} → {}   {kind}",
        c.at,
        show(&c.reference),
        show(&c.query)
    )
}

fn cmd_diff(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &["table", "max"], &["circular", "linear", "json"])?;
    if a.files.len() != 2 {
        return Err("give two files: pl diff <reference> <query>".into());
    }
    let table: u8 = match a.get("table") {
        Some(v) => v.parse().map_err(|e| format!("--table: {e}"))?,
        None => 11,
    };
    let fallback = pl_core::translate::table(table)
        .ok_or_else(|| format!("--table {table}: not an NCBI genetic code"))?;
    let max: usize = match a.get("max") {
        Some(v) => v.parse().map_err(|e| format!("--max: {e}"))?,
        None => 50,
    };

    let load = |path: &std::path::Path, what: &str| -> Result<pl_core::Molecule, String> {
        let data = read(path)?;
        let (mol, _, report) =
            load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
        note_first_record_only(&path.display().to_string(), &report, what);
        Ok(mol)
    };
    let refm = load(&a.files[0], "used as the reference")?;
    let qm = load(&a.files[1], "used as the query")?;
    let ref_label = a.files[0].display().to_string();
    let q_label = a.files[1].display().to_string();

    // Topology comes from the reference file, because whether a molecule is
    // circular is a fact about the molecule. The overrides are for a file that
    // records it wrongly, and `--linear` is offered beside `--circular` so that
    // "treat this as a line" is sayable at all: a circular reference is the
    // default for most of this corpus.
    let circular = if a.has("linear") {
        false
    } else if a.has("circular") {
        true
    } else {
        refm.topology.is_circular()
    };

    if refm.seq.is_empty() || qm.seq.is_empty() {
        return Err("one of these molecules has no sequence".into());
    }

    let p = pl_sanger::Params::default();
    let n = refm.seq.len() as u64;
    let report = pl_sanger::compare_reporting(&qm.seq, &[], &refm.seq, circular, &p);

    let report = match report {
        Ok(r) => r,
        Err(e) => {
            // Not an error: "these are not the same molecule" is an answer, and
            // it is a different answer from "this pair is too large to align",
            // which `Unplaced` keeps apart.
            if a.has("json") {
                println!(
                    "{{\n  \"reference\": {},\n  \"query\": {},\n  \"placed\": false,\n  \"why\": {}\n}}",
                    json_str(&ref_label),
                    json_str(&q_label),
                    json_str(&e.to_string())
                );
            } else {
                println!("{ref_label} → {q_label}");
                println!("  {e}");
            }
            return Ok(());
        }
    };

    let changes = pl_sanger::consequence::merge(&report.discrepancies, n);
    let annotated = refm
        .features
        .iter()
        .any(|f| pl_sanger::consequence::cds_of(f, n).is_some());

    // Per change, which coding regions it lands in and what it does to each.
    let per_change: Vec<Vec<pl_sanger::consequence::Consequence>> = changes
        .iter()
        .map(|c| pl_sanger::consequence::effects(&refm, std::slice::from_ref(c), fallback))
        .collect();

    // And per coding region, what all of its changes do together, which is not
    // the sum of the above: two compensating indels are each a frameshift and
    // together are not.
    let combined = pl_sanger::consequence::effects(&refm, &changes, fallback);

    // Where the query's own base 1 sits on the reference. Only stated for a
    // forward placement: on a reversed one the query's first base is at the
    // other end of the span and this number would name the wrong base.
    let starts_at = (!report.reversed).then_some(report.covered.0);

    if a.has("json") {
        println!("{{");
        println!("  \"reference\": {},", json_str(&ref_label));
        println!("  \"query\": {},", json_str(&q_label));
        println!("  \"reference_len\": {},", refm.seq.len());
        println!("  \"query_len\": {},", qm.seq.len());
        println!("  \"circular\": {circular},");
        println!("  \"placed\": true,");
        println!("  \"reversed\": {},", report.reversed);
        println!("  \"wrapped\": {},", report.wrapped);
        println!("  \"identity\": {:.6},", report.identity);
        match starts_at {
            Some(v) => println!("  \"query_starts_at\": {v},"),
            None => println!("  \"query_starts_at\": null,"),
        }
        println!("  \"differences\": [");
        for (i, c) in changes.iter().enumerate() {
            let comma = if i + 1 == changes.len() { "" } else { "," };
            print!(
                "    {{\"at\": {}, \"kind\": {}, \"ref\": {}, \"query\": {}, \"bases\": {}, \"consequences\": [",
                c.at,
                json_str(match c.kind {
                    pl_sanger::Op::Mismatch => "substitution",
                    pl_sanger::Op::Deletion => "deletion",
                    pl_sanger::Op::Insertion => "insertion",
                    pl_sanger::Op::Match => "match",
                }),
                json_str(&String::from_utf8_lossy(&c.reference)),
                json_str(&String::from_utf8_lossy(&c.query)),
                c.length_change()
            );
            for (k, v) in per_change[i].iter().enumerate() {
                print!(
                    "{}{{\"cds\": {}, \"effect\": {}, \"residue\": {}, \"protein_len\": {}}}",
                    if k == 0 { "" } else { ", " },
                    json_str(&v.cds),
                    json_str(v.effect.as_str()),
                    match v.first_changed {
                        Some(r) => r.to_string(),
                        None => "null".into(),
                    },
                    v.before.len()
                );
            }
            println!("]}}{comma}");
        }
        println!("  ],");
        println!("  \"coding\": [");
        for (i, v) in combined.iter().enumerate() {
            let comma = if i + 1 == combined.len() { "" } else { "," };
            println!(
                "    {{\"cds\": {}, \"effect\": {}, \"damaging\": {}, \"residue\": {}, \"bases\": {}, \"before\": {}, \"after\": {}}}{comma}",
                json_str(&v.cds),
                json_str(v.effect.as_str()),
                v.effect.is_damaging(),
                match v.first_changed {
                    Some(r) => r.to_string(),
                    None => "null".into(),
                },
                v.bases,
                json_str(&String::from_utf8_lossy(&v.before)),
                json_str(&String::from_utf8_lossy(&v.after)),
            );
        }
        println!("  ]");
        println!("}}");
        return Ok(());
    }

    println!("{ref_label} → {q_label}");
    println!(
        "  {} bp → {} bp   {} strand   {:.2}% identity",
        refm.seq.len(),
        qm.seq.len(),
        if report.reversed {
            "reverse"
        } else {
            "forward"
        },
        report.identity * 100.0
    );
    if let Some(s) = starts_at {
        if s != 1 {
            println!("  the query's first base is reference base {s}");
        }
    }
    if report.wrapped {
        println!("  the alignment crosses the origin");
    }

    if changes.is_empty() {
        if refm.seq.len() == qm.seq.len() && starts_at.is_some_and(|s| s != 1) {
            // The commonest false alarm in this comparison, named as the
            // non-event it is: a circular molecule has no first base, and two
            // files of one plasmid routinely disagree about where to start.
            println!("  identical — the same sequence written from a different origin");
        } else {
            println!("  identical");
        }
        return Ok(());
    }

    let damaging = combined.iter().filter(|v| v.effect.is_damaging()).count();
    println!(
        "  {} difference{}{}",
        changes.len(),
        if changes.len() == 1 { "" } else { "s" },
        if !annotated {
            String::new()
        } else if damaging == 0 {
            ", no coding region altered".into()
        } else {
            format!(", {damaging} coding region(s) altered")
        }
    );
    println!();

    for (i, c) in changes.iter().enumerate() {
        if i == max {
            println!("  … {} more — see --max", changes.len() - max);
            break;
        }
        println!("{}", diff_line(c));
        for v in &per_change[i] {
            println!("             in {}: {}", v.cds, v.describe());
        }
    }

    if !annotated {
        println!();
        println!(
            "  no CDS is annotated in {ref_label}, so nothing is said here about proteins; \
             annotate it first (pl annotate) to get that"
        );
        return Ok(());
    }

    // The combined reading, printed only where it adds something the
    // per-difference lines did not already say.
    let worth_repeating: Vec<&pl_sanger::consequence::Consequence> = combined
        .iter()
        .filter(|v| {
            let mine = changes
                .iter()
                .enumerate()
                .filter(|(i, _)| per_change[*i].iter().any(|w| w.cds == v.cds))
                .count();
            mine > 1
        })
        .collect();
    if !worth_repeating.is_empty() {
        println!();
        println!("  with every difference applied together:");
        for v in worth_repeating {
            println!("    {}: {}", v.cds, v.describe());
        }
    }
    Ok(())
}

/// An ORF's protein, in the convention a CDS record uses.
///
/// Two departures from a raw per-codon translation, both following from the
/// fact that an ORF has a *decided* beginning and end:
///
///   * The initiator becomes `M`. A ribosome starting at GTG, TTG or ATT still
///     puts methionine there; GenBank CDS records show it, and Biopython does
///     the same behind `cds=True`. `tet(A)` was being reported as starting with
///     valine.
///   * The terminal codon renders as `*`, not as its residue. That only differs
///     in tables 27, 28 and 31, where a codon is both a stop and an amino acid
///     — but there the ORF finder has already ruled that translation stops
///     here, and printing `W` for the last codon would contradict the boundary
///     the same table just drew.
fn orf_protein(code: pl_core::translate::Code, bases: &[u8], complete: bool) -> Vec<u8> {
    if !complete {
        return code.translate_cds(bases);
    }
    let body = &bases[..bases.len().saturating_sub(3)];
    let mut out = code.translate_cds(body);
    out.push(b'*');
    out
}

fn cmd_orfs(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &["table", "min-aa", "seq"],
        &[
            "tables",
            "any-start",
            "complete-only",
            "circular",
            "translate",
            "json",
        ],
    )?;

    if a.has("tables") {
        if a.has("json") {
            println!("{{\n  \"tables\": [");
            let all: Vec<_> = pl_core::translate::all_tables().collect();
            for (i, c) in all.iter().enumerate() {
                println!(
                    "    {{\"id\": {}, \"name\": {}, \"aas\": {}, \"starts\": {}}}{}",
                    c.id,
                    json_str(c.name()),
                    json_str(c.amino_acids()),
                    json_str(c.start_codons()),
                    if i + 1 == all.len() { "" } else { "," }
                );
            }
            println!("  ]\n}}");
            return Ok(());
        }
        println!("NCBI genetic codes\n");
        for c in pl_core::translate::all_tables() {
            println!(
                "  {:>2}  {:<44}{}",
                c.id,
                c.name(),
                if c.is_stop(b"TGA") {
                    ""
                } else {
                    "  TGA is not a stop"
                }
            );
        }
        return Ok(());
    }

    // 11, not 1: this is a plasmid tool, and its molecules are read in
    // bacteria. Table 11 differs only in allowing more initiation codons, so
    // defaulting to 1 would silently miss the GTG- and TTG-started markers that
    // fill the vectors people actually clone with.
    let id: u8 = match a.get("table") {
        Some(v) => v
            .parse()
            .map_err(|_| format!("--table {v:?}: expected a number"))?,
        None => 11,
    };
    let code = pl_core::translate::table(id)
        .ok_or_else(|| format!("--table {id}: no such NCBI code (try --tables)"))?;

    let mut p = pl_core::orf::Params::default();
    if let Some(v) = a.get("min-aa") {
        p.min_aa = v
            .parse()
            .map_err(|_| format!("--min-aa {v:?}: expected a number"))?;
    }
    p.require_start = !a.has("any-start");
    p.include_incomplete = !a.has("complete-only");

    let (seq, circular, label) = match a.get("seq") {
        Some(s) => (
            s.as_bytes().to_vec(),
            a.has("circular"),
            "<--seq>".to_string(),
        ),
        None => {
            let path = a.files.first().ok_or("give a file, or --seq")?;
            let data = read(path)?;
            let (mol, _, report) =
                load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
            note_first_record_only(&path.display().to_string(), &report, "read for ORFs");
            refuse_without_bases(&path.display().to_string(), &mol, "read for ORFs")?;
            (
                mol.seq.clone(),
                mol.topology.is_circular(),
                path.display().to_string(),
            )
        }
    };

    let orfs = pl_core::orf::find_orfs(&seq, code, circular, &p);
    let n = seq.len();

    // Read an ORF's bases the way its coordinates say to. `start..end` always
    // runs low-to-high along the plus strand, wrapping the origin when
    // `end < start`; a reverse ORF is that same span read the other way.
    let bases_of = |o: &pl_core::orf::Orf| -> Vec<u8> {
        let span: Vec<u8> = (0..o.bases())
            .map(|j| seq[(o.start as usize - 1 + j) % n])
            .collect();
        if o.strand == pl_core::Strand::Reverse {
            pl_core::reverse_complement(&span)
        } else {
            span
        }
    };

    if a.has("json") {
        println!("{{\n  \"table\": {id},\n  \"orfs\": [");
        for (i, o) in orfs.iter().enumerate() {
            print!(
                // `bp` and `laps` are not decoration. `start..end` is an
                // inclusive span round the circle, and it stops being the ORF's
                // extent the moment `laps > 0`: a stop-free run longer than the
                // whole molecule comes back as 5..18 on a 19 bp circle for an
                // ORF of 33 bases, with `start < end`, so nothing in the record
                // looks wrong and the reader is 19 bases short with no way to
                // tell. `bases_of` above already reads `o.bases()`, which is
                // why `protein` was right while the coordinates printed beside
                // it were a whole lap short — one line disagreeing with itself.
                // Audit 2026-07-28 #6 added `Orf::laps` and `Orf::bases()` to
                // pl-core and stopped there; this is the reader they were for.
                "    {{\"start\": {}, \"end\": {}, \"bp\": {}, \"laps\": {}, \"strand\": {}, \"frame\": {}, \"aa_len\": {}, \"start_codon\": {}, \"complete\": {}, \"wrapped\": {}, \"protein\": {}}}{}",
                o.start,
                o.end,
                o.bases(),
                o.laps,
                json_str(if o.strand == pl_core::Strand::Reverse { "-" } else { "+" }),
                o.frame,
                o.aa_len,
                json_str(&String::from_utf8_lossy(&o.start_codon)),
                o.complete,
                o.wrapped,
                json_str(&String::from_utf8_lossy(&orf_protein(code, &bases_of(o), o.complete))),
                if i + 1 == orfs.len() { "" } else { "," }
            );
            println!();
        }
        println!("  ]\n}}");
        return Ok(());
    }

    println!(
        "{label}, {n} bp {}",
        if circular { "circular" } else { "linear" }
    );
    println!("table {id} — {}\n", code.name());
    if orfs.is_empty() {
        println!("  no ORF of {} aa or more", p.min_aa);
    }
    for o in &orfs {
        println!(
            "  {} {:>7}..{:<7} {:>5} aa  {}{}{}",
            if o.strand == pl_core::Strand::Reverse {
                "-"
            } else {
                "+"
            },
            o.start,
            o.end,
            o.aa_len,
            String::from_utf8_lossy(&o.start_codon),
            // A lap has to be said out loud, because the coordinates cannot say
            // it: `start..end` is an inclusive span round the circle, so an ORF
            // that runs past the origin and on past its own start reads as the
            // short arc it ends on. On a 19 bp circle a 33-base ORF printed
            // "5..18 + 10 aa", a range of 14 bases, with `start < end` so not
            // even the wrap was visible. `bases_of` above already reads
            // `o.bases()`, so the translation under `--translate` was the full
            // length while the coordinates on this line were not.
            match o.laps {
                0 if o.wrapped => "  crosses origin".to_string(),
                0 => String::new(),
                l => format!(
                    "  crosses origin, and laps the molecule {l} more time(s) — {} bp in all",
                    o.bases()
                ),
            },
            if o.complete {
                ""
            } else {
                "  no stop — runs off the end"
            }
        );
        if a.has("translate") {
            let aa = orf_protein(code, &bases_of(o), o.complete);
            for chunk in aa.chunks(60) {
                println!("      {}", String::from_utf8_lossy(chunk));
            }
        }
    }
    if !orfs.is_empty() {
        println!("\n  {} ORF(s)", orfs.len());
    }
    if !code.is_stop(b"TGA") {
        println!("  note: table {id} reads TGA as an amino acid, not a stop");
    }
    for c in [b"TAA", b"TAG", b"TGA"] {
        if code.is_ambiguous_stop(c) {
            println!(
                "  note: {} is both a stop and {} in table {id} — where it \
                 terminates depends on context this tool does not have",
                String::from_utf8_lossy(c),
                code.codon(c) as char
            );
        }
    }
    // A frame with no stop anywhere on a circle has no ORF to report, because
    // every start in it is equally first. Say so rather than leave a silent gap.
    for (st, f) in pl_core::stopless_frames(&seq, code, circular) {
        println!(
            "  note: frame {}{f} has no stop codon anywhere on this circle",
            if st == pl_core::Strand::Reverse {
                "-"
            } else {
                "+"
            }
        );
    }
    Ok(())
}

/// Where primers anneal on a template, with footprint and tail kept apart.
///
/// The distinction is the whole point: only the footprint is duplex on the
/// first cycle, so it is the footprint a Tm belongs to. This sentence had
/// drifted onto `cmd_licences`, three functions and a thousand lines away.
fn cmd_primers(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &["seed", "primer", "seq"],
        &["circular", "seed-mismatch", "exact", "json"],
    )?;

    let mut params = pl_primer::Params::default();
    if let Some(v) = a.get("seed") {
        // The bounds come from `pl-primer`, not from two literals here.
        //
        // They were literals -- `(8..=35)` and the string `expected 8 to 35` --
        // and that was sound while this was the only surface offering the
        // control. `bins/pl-gui`'s Primers tab is now a second one, and two
        // independently written ranges over one engine parameter is how a GUI
        // comes to accept a seed the CLI refuses. See `pl_primer::SEED_MIN` for
        // the argument and for why the numbers are what they are.
        params.seed_len = v
            .parse()
            .ok()
            .filter(|n| (pl_primer::SEED_MIN..=pl_primer::SEED_MAX).contains(n))
            .ok_or_else(|| {
                format!(
                    "--seed {v:?}: expected {} to {}",
                    pl_primer::SEED_MIN,
                    pl_primer::SEED_MAX
                )
            })?;
    }
    params.seed_mismatch = a.has("seed-mismatch");
    // `--exact` is the pydna/SnapGene rule: the footprint stops at the first
    // mismatch rather than extending through isolated ones.
    params.extend_mismatches = !a.has("exact");

    let primers: Vec<String> = a.get_all("primer").iter().map(|s| s.to_string()).collect();
    if primers.is_empty() {
        return Err("give at least one --primer".into());
    }

    let (seq, circular, label) = match a.get("seq") {
        Some(s) => (
            s.as_bytes().to_vec(),
            a.has("circular"),
            "<--seq>".to_string(),
        ),
        None => {
            let path = a.files.first().ok_or("give a template file, or --seq")?;
            let data = read(path)?;
            let (mol, _, report) =
                load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
            note_first_record_only(&path.display().to_string(), &report, "used as the template");
            refuse_without_bases(&path.display().to_string(), &mol, "anneal a primer to")?;
            (
                mol.seq.clone(),
                mol.topology.is_circular(),
                path.display().to_string(),
            )
        }
    };

    if a.has("json") {
        println!(
            "{{
  \"bindings\": ["
        );
        let mut first = true;
        for pr in &primers {
            for b in pl_primer::find_bindings(pr.as_bytes(), &seq, circular, &params) {
                if !first {
                    println!(",");
                }
                first = false;
                print!(
                    "    {{\"primer\": {}, \"start\": {}, \"end\": {}, \"strand\": {},                      \"footprint\": {}, \"tail\": {}, \"mismatches\": {}}}",
                    json_str(pr),
                    b.start,
                    b.end,
                    json_str(b.strand.as_str()),
                    json_str(&b.footprint_str()),
                    json_str(&b.tail_str()),
                    b.mismatches.len()
                );
            }
        }
        println!(
            "
  ]
}}"
        );
        return Ok(());
    }

    println!(
        "{label}, {} bp {}",
        seq.len(),
        if circular { "circular" } else { "linear" }
    );
    println!(
        "3'-anchored seed of {} bases{}
",
        params.seed_len,
        if params.seed_mismatch {
            ", one mismatch allowed (never at the 3' end)"
        } else {
            ", exact"
        }
    );
    let mut any = false;
    for pr in &primers {
        let bindings = pl_primer::find_bindings(pr.as_bytes(), &seq, circular, &params);
        println!("{pr}  ({} nt)", pr.len());
        if bindings.is_empty() {
            println!("     no binding site");
            continue;
        }
        any = true;
        for b in &bindings {
            let tm = match b.tm {
                Some(t) => format!("{t:5.1}C"),
                None => "    -".into(),
            };
            println!(
                "  {} {:>7}..{:<7} {tm}  footprint {}{}{}",
                b.strand.as_str(),
                b.start,
                b.end,
                b.footprint_str(),
                if b.has_tail() {
                    format!("   tail {}", b.tail_str())
                } else {
                    String::new()
                },
                if b.mismatches.is_empty() {
                    String::new()
                } else {
                    format!("   {} mismatch(es)", b.mismatches.len())
                }
            );
        }
        if bindings.len() > 1 {
            println!(
                "     {} sites: this primer is not specific to one place",
                bindings.len()
            );
        }
    }
    if any {
        println!(
            "
Tm is over the annealed footprint only; a 5' tail never contributes to it"
        );
    }
    Ok(())
}

/// Pick a primer pair for a region.
///
/// Every numeric option is validated with a **positive** test —
/// `v.is_finite() && (lo..=hi).contains(&v)` — never `!(v <= 0.0)`. NaN fails
/// every comparison and slipped past exactly that guard in `pl-thermo`, where
/// `--na nan` parsed, failed `NaN > 0.0`, and printed the 1 M number under a
/// method line reading "0 mM Na+".
fn cmd_design(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &[
            "region",
            "seq",
            "mode",
            "flank",
            "len",
            "len-opt",
            "tm",
            "tm-opt",
            "tm-diff",
            "gc",
            "gc-clamp",
            "max-poly",
            "product",
            "product-opt",
            "max",
            "add-5",
            "add-3",
            "spacer",
            "vector",
            "off-seed",
            "table",
            "na",
            "oligo",
            "salt",
        ],
        &[
            "circular",
            "rt",
            "gc-hard",
            "no-specificity",
            "json",
            "vector-circular",
            "dam-",
            "dcm-",
            "cpg",
        ],
    )?;

    // The Tm knobs, spelled exactly as `pl tm` spells them. Two spellings of
    // one model is how a user ends up unable to reproduce their own number.
    let mut c = pl_design::Constraints {
        tm_method: match a.get("table").unwrap_or("1998") {
            "1998" => pl_thermo::Method::default(),
            "2004" => pl_thermo::Method::santalucia_2004(),
            other => return Err(format!("--table {other:?}: expected 1998 or 2004")),
        },
        ..Default::default()
    };
    if let Some(v) = a.get("na") {
        c.tm_method.na_molar = number(v, "--na", 0.000_001, 5_000.0)? * 1e-3;
    }
    if let Some(v) = a.get("oligo") {
        c.tm_method.oligo_molar = number(v, "--oligo", 0.000_001, 1e9)? * 1e-9;
    }
    c.tm_method.salt = match a.get("salt").unwrap_or("santalucia") {
        "santalucia" => pl_thermo::SaltCorrection::SantaLucia1998,
        "schildkraut" => pl_thermo::SaltCorrection::SchildkrautLifson,
        "none" => pl_thermo::SaltCorrection::None,
        other => {
            return Err(format!(
                "--salt {other:?}: expected santalucia, schildkraut or none"
            ))
        }
    };

    // `--rt` is applied BEFORE the explicit options, so an explicit --product
    // or --tm still wins. A preset that overrode what the user typed would be
    // the worst of both.
    if a.has("rt") {
        c = c.rt_pcr();
    }

    if let Some(v) = a.get("mode") {
        c.mode = pl_design::Mode::parse(v)
            .ok_or_else(|| format!("--mode {v:?}: expected contain or within"))?;
    }
    if let Some(v) = a.get("flank") {
        c.flank = number(v, "--flank", 0.0, 100_000.0)? as u64;
    }
    if let Some(v) = a.get("len") {
        // From the constants, not from 8.0/60.0 written out again. pl-design's
        // widening advice now NAMES this lower bound as what the tool accepts
        // ("--len accepts down to 8"), so a literal here and a constant there
        // are two spellings of one contract that can drift apart silently — and
        // the way it would show is advice telling the user to pass a value this
        // parser then rejects.
        let (lo, hi) = range(
            v,
            "--len",
            pl_design::Constraints::LEN_HARD_MIN as f64,
            pl_design::Constraints::LEN_HARD_MAX as f64,
        )?;
        c.len_min = lo as usize;
        c.len_max = hi as usize;
        c.len_opt = c.len_opt.clamp(c.len_min, c.len_max);
    }
    if let Some(v) = a.get("len-opt") {
        c.len_opt = number(v, "--len-opt", c.len_min as f64, c.len_max as f64)? as usize;
    }
    if let Some(v) = a.get("tm") {
        let (lo, hi) = range(v, "--tm", -50.0, 150.0)?;
        c.tm_min = lo;
        c.tm_max = hi;
        c.tm_opt = (c.tm_min + c.tm_max) / 2.0;
    }
    if let Some(v) = a.get("tm-opt") {
        c.tm_opt = number(v, "--tm-opt", c.tm_min, c.tm_max)?;
    }
    if let Some(v) = a.get("tm-diff") {
        c.tm_diff_max = number(v, "--tm-diff", 0.0, 100.0)?;
    }
    if let Some(v) = a.get("gc") {
        let (lo, hi) = range(v, "--gc", 0.0, 100.0)?;
        c.gc_min = lo;
        c.gc_max = hi;
    }
    c.gc_hard = a.has("gc-hard");
    if let Some(v) = a.get("gc-clamp") {
        let (lo, hi) = range(v, "--gc-clamp", 0.0, 5.0)?;
        c.gc_clamp_min = lo as usize;
        c.gc_clamp_max = hi as usize;
    }
    if let Some(v) = a.get("max-poly") {
        c.max_poly = number(v, "--max-poly", 1.0, 30.0)? as usize;
        c.max_poly_g = c.max_poly_g.min(c.max_poly);
    }
    if let Some(v) = a.get("product") {
        let (lo, hi) = range(v, "--product", 20.0, 100_000.0)?;
        c.product_min = lo as u64;
        c.product_max = hi as u64;
    }
    if let Some(v) = a.get("product-opt") {
        c.product_target = Some(number(v, "--product-opt", 20.0, 100_000.0)? as u64);
    }
    // A target outside the window is kept and DISCLOSED rather than dropped.
    //
    // This used to be a `.filter()` on the `--product` arm above, which could
    // only ever prune the `--rt` preset's target: argument order in this
    // function is fixed, so a user's `--product-opt` was always read afterwards
    // and never saw it. Two sources of the same field, one silently pruned and
    // one not.
    //
    // Dropping the filter rather than moving it, because pl-design now says
    // what it was hiding: `Constraints::describe()` prints
    // "target N bp OUTSIDE that window", `Report::warnings` names it, and the
    // size term still ranks monotonically, so an out-of-window target degrades
    // to a visible preference instead of vanishing. Moving the filter down here
    // would have made the two sources consistent by silencing both.
    // bins/pl-gui/src/design.rs clamps in the panel, where the user can see the
    // number move.
    if let Some(v) = a.get("max") {
        c.max_pairs = number(v, "--max", 1.0, 200.0)? as usize;
    }
    if let Some(v) = a.get("off-seed") {
        c.off_seed = number(v, "--off-seed", 8.0, 32.0)? as usize;
    }
    c.specificity = !a.has("no-specificity");

    let spacer = a.get("spacer").unwrap_or("").as_bytes().to_vec();
    if let Some(b) = spacer
        .iter()
        .find(|b| !matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
    {
        return Err(format!(
            "--spacer contains {:?}, which is not a DNA base. A tail is real DNA that has to \
             be ordered.",
            *b as char
        ));
    }
    for (flag, slot) in [("add-5", 0usize), ("add-3", 1usize)] {
        let Some(name) = a.get(flag) else { continue };
        let e = pl_enzymes::by_name(name).ok_or_else(|| {
            format!(
                "--{flag} {name:?}: not in the shipped table. {} enzymes are available; \
                 pl digest --enzyme lists them.",
                pl_enzymes::ENZYMES.len()
            )
        })?;
        let spec = pl_design::params::Tailspec {
            enzyme: e,
            spacer: spacer.clone(),
        };
        if slot == 0 {
            c.tail_five = Some(spec);
        } else {
            c.tail_three = Some(spec);
        }
    }

    // A flag that silently does nothing is a defect here for the same reason an
    // unknown flag is (see `parse_args`). Everything `--vector` produces comes
    // out of the `[tail_five, tail_three]` loop at the end of this function, so
    // with neither `--add-5` nor `--add-3` given, the vector was read, parsed
    // and put through both no-bases gates -- and then never mentioned: `pl
    // design t.fa --region 400..1000 --vector pUC19.gb` printed a full report in
    // which the word "vector" did not occur once, exit 0, and `--json`'s
    // `warnings` carried nothing about it either. Because the gates run first,
    // an unusable vector errored loudly while a usable one produced total
    // silence, so the silence read as a clean bill of health rather than as an
    // ignored flag. `--spacer` is inert the same way: validated as DNA, then
    // discarded.
    if c.tail_five.is_none() && c.tail_three.is_none() {
        if a.has("vector") {
            return Err(
                "--vector needs --add-5 or --add-3: what is counted in the vector is \
                        the sites those flags add, and with neither there is nothing to count"
                    .into(),
            );
        }
        if a.has("spacer") {
            return Err(
                "--spacer needs --add-5 or --add-3: a spacer is the bases 5' of an \
                        added site, and with neither flag no site is added"
                    .into(),
            );
        }
    }
    for flag in ["vector-circular", "dam-", "dcm-", "cpg"] {
        if a.has(flag) && !a.has("vector") {
            return Err(format!(
                "--{flag} needs --vector: it says how to read the vector, and no vector was given"
            ));
        }
    }

    let region_text = a
        .get("region")
        .ok_or("give --region A..B, the target to amplify")?;
    let (rs, re) = region_text
        .split_once("..")
        .ok_or_else(|| format!("--region {region_text:?}: expected A..B"))?;
    let region = pl_design::Region::new(
        rs.trim()
            .parse::<u64>()
            .map_err(|e| format!("--region: {e}"))?,
        re.trim()
            .parse::<u64>()
            .map_err(|e| format!("--region: {e}"))?,
    );

    // The template, and the two no-bases files refused in their own terms by
    // pl-design rather than by a sentence restated here.
    let (mol, label) = match a.get("seq") {
        Some(s) => (
            pl_core::Molecule {
                name: "<--seq>".into(),
                seq: s.as_bytes().to_vec(),
                topology: if a.has("circular") {
                    pl_core::Topology::Circular
                } else {
                    pl_core::Topology::Linear
                },
                ..Default::default()
            },
            "<--seq>".to_string(),
        ),
        None => {
            let path = a.files.first().ok_or("give a template file, or --seq")?;
            let data = read(path)?;
            let (mol, _, report) =
                load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
            note_first_record_only(&path.display().to_string(), &report, "used as the template");
            (mol, path.display().to_string())
        }
    };

    // Said BEFORE the scan, not after it. The off-target check is what this
    // tool does that a designer deferring specificity to BLAST cannot, and on
    // a bacterial chromosome it is also the whole runtime: measured, 3 s at
    // 500 kb, 17 s at 1 Mb, 65 s at 2 Mb of random sequence and about five and
    // a half minutes on a real 9.1 Mb chromosome. The GUI refuses templates
    // over 200 kb and sends the user here, so here is where the cost has to be
    // stated. It is not lowered by shortening the seed -- see
    // `Constraints::OFF_SEED` for why raising it would buy the time by making
    // the answer worse -- so the honest move is to name the knobs.
    if c.specificity && mol.seq.len() as u64 > pl_design::Constraints::SCAN_NOTICE_BP {
        eprintln!(
            "pl: {} bp template: the off-target scan is the slow part here and grows faster \
             than the template -- measured on random sequence, 3 s at 500 kb, 17 s at 1 Mb, \
             65 s at 2 Mb, about 5 minutes at 9 Mb. --no-specificity skips it and the report \
             says so; a smaller --flank or a narrower --region enumerates fewer candidates.",
            mol.seq.len()
        );
    }

    let mut r = pl_design::design_molecule(&mol, region, &c).map_err(|e| e.to_string())?;

    // A vector, if one was given, is a separate molecule and gets a separate
    // line. "Absent from the product, present 3x in the vector" is a different
    // problem from an internal site and collapsing the two makes it unfixable.
    //
    // Methylation is asked about the VECTOR only, and is now actually asked.
    // A PCR product is synthesised from dNTPs in vitro and is unmethylated, so
    // running the Dam/Dcm rules over it would spuriously reject ClaI, XbaI and
    // the rest for a molecule they cut perfectly -- `tail.rs` says why. A
    // vector, though, came out of a miniprep, and an ordinary lab strain is
    // dam+ dcm+. Until a reviewer checked, this block called `cut_positions`
    // and nothing else while two comments claimed methylation was applied
    // here: a ClaI site sitting inside GATCGATC was reported as "1 time --
    // which is what you want: that is where the insert goes", and the user
    // linearises a dam+ prep, gets no cut, and loses a week.
    if let Some(v) = a.get("vector") {
        let data = read(Path::new(v))?;
        let (mut vec_mol, _, vec_report) =
            load_with_report(&data).map_err(|e| format!("{v}: {e}"))?;
        // Refused, not noted. The load report was bound to `_` here -- the only
        // `_`-bound one left in this binary -- so a two-record `multi.fa` whose
        // first record has no EcoRI site and whose second has three was judged
        // on record 1 and the verdict printed as a statement about the file:
        // "EcoRI reads 0 sites in multi.fa (2000 bp, read as LINEAR) and cuts 0
        // of them -- so it cannot open this vector", exit 0, empty stderr, and
        // the same sentence inside `--json`'s `warnings[]` where a stderr note
        // could not be seen at all. Passing the same file as template and
        // vector in one command reported it honestly once and silently once.
        // `note_first_record_only` is not enough here the way it is for
        // `digest`: "which backbone" is not a question record 1 can answer, so
        // this refuses the way `convert` and `export` refuse a multi-record
        // input.
        if vec_report.truncated() {
            return Err(format!(
                "--vector {v}: holds {} records and only the first would be scanned. \
                 Which record is the backbone is not something this can guess -- split the \
                 file and name the one you mean.",
                vec_report.records
            ));
        }
        // The same two no-bases gates the template gets, in the same words --
        // an annotation track scored as "cuts 0 times -- so it cannot open
        // this vector" is a verdict derived from zero bases, and a user
        // comparing backbones eliminates one on it.
        if vec_mol.is_annotation_track() {
            return Err(format!(
                "--vector {v}: {}",
                pl_design::DesignError::AnnotationTrack {
                    features: vec_mol.features.len(),
                }
            ));
        }
        if vec_mol.sequence_absent() {
            return Err(format!(
                "--vector {v}: {}",
                pl_design::DesignError::SequenceAbsent {
                    declared: vec_mol.declared_len.unwrap_or(0),
                }
            ));
        }
        // FASTA carries no topology, so a site straddling a plasmid's origin
        // read as linear is reported as absent -- measured: a 2,400 bp vector
        // whose only EcoRI site spans base 1 came back "cuts 0 times".
        // `--vector-circular` says so explicitly, and the line below states
        // which topology was assumed, the way `pl digest`'s header does.
        if a.has("vector-circular") {
            vec_mol.topology = pl_core::Topology::Circular;
        }
        let meth = pl_core::Methylation {
            dam: !a.has("dam-"),
            dcm: !a.has("dcm-"),
            ecoki: false,
            // Not a flag any container carries, and not the ordinary case for
            // a plasmid grown in E. coli, so it is opt-in.
            cpg: a.has("cpg"),
        };
        for spec in [&c.tail_five, &c.tail_three].into_iter().flatten() {
            // `cut_sites` rather than `cut_positions`, because methylation is a
            // question about the recognition site and recovering the site
            // start back from the cut is the arithmetic that was already wrong
            // once in the GUI, on origin-straddling sites.
            let sites = pl_enzymes::cut_sites(&vec_mol.seq, vec_mol.topology, spec.enzyme);
            let mut affected: Vec<(u64, pl_enzymes::methylation::SiteEffect)> = Vec::new();
            for s in &sites {
                if let Some(e) = pl_enzymes::methylation::site_effect(
                    spec.enzyme,
                    &vec_mol.seq,
                    (s.site_start - 1) as usize,
                    vec_mol.topology,
                    &meth,
                ) {
                    affected.push((s.site_start, e));
                }
            }
            affected.sort_by_key(|(p, _)| *p);
            affected.dedup_by_key(|(p, _)| *p);
            let cuts = sites.len();
            let dead = affected
                .iter()
                .filter(|(_, e)| e.effect == pl_enzymes::methylation::Effect::Blocked)
                .count();
            // The verdict is about the sites that will actually be cut. A
            // blocked site is not "where the insert goes"; it is a site that
            // does nothing.
            let live = cuts.saturating_sub(dead);
            let mut line = format!(
                "{} reads {} site{} in {} ({} bp, {}) and cuts {} of them -- {}",
                spec.enzyme.name,
                cuts,
                if cuts == 1 { "" } else { "s" },
                v,
                vec_mol.seq.len(),
                if vec_mol.topology.is_circular() {
                    "circular".to_string()
                } else {
                    "read as LINEAR; pass --vector-circular if it is a plasmid".to_string()
                },
                live,
                match live {
                    0 => "so it cannot open this vector".to_string(),
                    1 => "which is what you want: that is where the insert goes".to_string(),
                    n => format!("so the digest fragments the vector into {n} pieces"),
                }
            );
            for (pos, e) in &affected {
                line.push_str(&format!(
                    ". The site at {pos} is {} by {} methylation in the dam{} dcm{} prep \
                     assumed here -- grow the vector in a dam-/dcm- strain, or pass \
                     --dam-/--dcm- if this prep already is",
                    e.effect.as_str(),
                    e.methylase.name(),
                    if meth.dam { "+" } else { "-" },
                    if meth.dcm { "+" } else { "-" },
                ));
            }
            r.warnings.push(line);
        }
    }

    if a.has("json") {
        print!("{}", r.json(&label));
    } else {
        print!("{}", r.text(&label));
    }
    Ok(())
}

/// A finite number inside a range, refused positively.
fn number(v: &str, flag: &str, lo: f64, hi: f64) -> Result<f64, String> {
    let x: f64 = v.trim().parse().map_err(|e| format!("{flag} {v:?}: {e}"))?;
    // A positive test, not `!(x < lo)`: NaN fails every comparison and would
    // slip through the negation.
    if x.is_finite() && (lo..=hi).contains(&x) {
        Ok(x)
    } else {
        Err(format!("{flag} {v:?}: expected a number from {lo} to {hi}"))
    }
}

fn range(v: &str, flag: &str, lo: f64, hi: f64) -> Result<(f64, f64), String> {
    let (a, b) = v
        .split_once("..")
        .ok_or_else(|| format!("{flag} {v:?}: expected MIN..MAX"))?;
    let a = number(a, flag, lo, hi)?;
    let b = number(b, flag, lo, hi)?;
    if a > b {
        return Err(format!("{flag} {v:?}: {a} is greater than {b}"));
    }
    Ok((a, b))
}

/// Read a Sanger chromatogram.
fn cmd_trace(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &["svg", "bases", "width"], &["accessible", "json"])?;
    a.require_files()?;
    let mut claimed: Vec<PathBuf> = Vec::new();
    let mut renamed = 0usize;
    for path in &a.files {
        let data = read(path)?;
        let t = match pl_abif::parse(&data) {
            Ok(t) => t,
            Err(e) => {
                eprintln!("pl: {}: {e}", path.display());
                continue;
            }
        };
        if let Some(out) = a.get("svg") {
            let mut o = pl_draw::trace::Options {
                palette: if a.has("accessible") {
                    pl_draw::trace::Palette::Accessible
                } else {
                    pl_draw::trace::Palette::Classic
                },
                ..Default::default()
            };
            if let Some(w) = a.get("width") {
                o.width = w
                    .parse()
                    .map_err(|_| format!("--width {w:?}: expected a number"))?;
            }
            if let Some(r) = a.get("bases") {
                let (s, e) = r
                    .split_once("..")
                    .ok_or_else(|| format!("--bases {r:?}: expected FIRST..LAST"))?;
                o.bases = Some((
                    s.parse().map_err(|_| format!("--bases {r:?}"))?,
                    e.parse().map_err(|_| format!("--bases {r:?}"))?,
                ));
            }
            let name = path.file_name().unwrap_or_default().to_string_lossy();
            let view = pl_draw::trace::View {
                channels: [
                    &t.channels[0],
                    &t.channels[1],
                    &t.channels[2],
                    &t.channels[3],
                ],
                base_order: t.base_order,
                peaks: &t.peaks,
                sequence: &t.sequence,
                quality: &t.quality,
                title: &name,
            };
            let (scene, rep) = view.to_scene(&o);
            let svg = pl_draw::svg_of(&scene);
            // With several inputs, one `--svg` path would overwrite itself; a
            // silent last-writer-wins is the wrong answer to that.
            let desired = if a.files.len() > 1 {
                std::path::PathBuf::from(out).with_file_name(format!(
                    "{}.svg",
                    path.file_stem().unwrap_or_default().to_string_lossy()
                ))
            } else {
                std::path::PathBuf::from(out)
            };
            let out = claim_output(desired, path, &mut claimed, &mut renamed)?;
            std::fs::write(&out, svg.as_bytes()).map_err(|e| format!("{}: {e}", out.display()))?;
            println!(
                "{} -> {}  ({} bases, {} samples{})",
                path.display(),
                out.display(),
                rep.bases_drawn,
                rep.samples,
                if rep.decimated_to > 0 {
                    format!(", decimated to {} points", rep.decimated_to)
                } else {
                    String::new()
                }
            );
            for n in &rep.notes {
                println!("  note: {n}");
            }
            continue;
        }
        if a.has("json") {
            println!(
                "{{\"file\": {}, \"sequence\": {}, \"length\": {}, \"edited\": {},                  \"mean_quality\": {}, \"sample\": {}}}",
                json_str(&path.display().to_string()),
                json_str(&String::from_utf8_lossy(&t.sequence)),
                t.sequence.len(),
                t.edited(),
                match t.mean_quality() {
                    // Full precision: rounding here made a differential
                    // against Biopython report 292 disagreements that were
                    // entirely this format string.
                    Some(q) => format!("{q}"),
                    None => "null".into(),
                },
                json_str(&t.sample_name)
            );
            continue;
        }
        println!("{}", path.display());
        println!(
            "{:>10} bases   {:>4} ambiguous   {}",
            t.sequence.len(),
            t.ambiguous(),
            // `None` is NO NUMBER, and the file decides which of the two
            // things that means -- see [`quality_absence`]. The wording is
            // also now the GUI's, so `pl trace` and the Reads panel say the
            // same sentence about the same bytes.
            match t.mean_quality() {
                Some(q) => format!("mean quality {q:.1}"),
                None => quality_absence(t.quality_was_dropped()).to_string(),
            }
        );
        if !t.sample_name.is_empty() {
            println!("{:>10}   {}", "sample", t.sample_name);
        }
        // A human's correction is a fact the file carries, and it differs from
        // the machine's call in most real traces. Showing one and hiding the
        // other is how a user reads a sequence nobody meant them to read.
        match (t.edited(), t.edit_distance()) {
            (true, Some(n)) => println!(
                "{:>10}   a human edited {n} base(s); the machine's call is shown",
                "edited"
            ),
            (true, None) => println!(
                "{:>10}   a human's version differs in length from the machine's",
                "edited"
            ),
            _ => {}
        }
        println!("{}", String::from_utf8_lossy(&t.sequence));
        println!();
    }
    Ok(())
}

/// Emit digest fragments for the differential test against pydna.
///
/// Reads `id \t enzyme \t topology \t sequence` and writes one JSON object per
/// line with every fragment's watson, crick and overhang. All three are
/// reported because a fragment can have the right length and the wrong end
/// shape, and only the overhang shows it.
fn cmd_cut_adapter(args: &[String]) -> Result<(), String> {
    // See `cmd_licences`: the other verb that accepted any option in silence
    // until 2026-09-03. Its only caller outside a terminal,
    // reference/python/tests/xcheck_clone.py, passes no arguments at all.
    parse_args(args, &[], &[])?;
    let mut input = String::new();
    std::io::Read::read_to_string(&mut std::io::stdin(), &mut input).map_err(|e| e.to_string())?;

    for line in input.lines() {
        let f: Vec<&str> = line.trim_end().split('\t').collect();
        if f.len() < 4 {
            continue;
        }
        let (id, enzyme, topology, seq) = (f[0], f[1], f[2], f[3]);
        let Some(e) = pl_enzymes::by_name(enzyme) else {
            println!(
                "{{{}: {}, {}: []}}",
                json_str("id"),
                json_str(id),
                json_str("fragments")
            );
            continue;
        };
        let d = pl_clone::Dseq::new(seq, topology == "circular");
        // A refusal is reported, not spelled the same as "this enzyme does not
        // cut". `cut` hands back an empty Vec when the molecule is not DNA, and
        // this adapter printed that as `"fragments": []` — indistinguishable
        // from a genuine non-cutter, in the one output whose whole job is to be
        // compared against pydna. The success shape is untouched, so
        // `reference/python/tests/xcheck_clone.py` reads exactly what it read
        // before; the `error` key appears only on a case that could not run.
        let cut = match pl_clone::try_cut(&d, e) {
            Ok(f) => f,
            Err(err) => {
                println!(
                    "{{{}: {}, {}: {}, {}: []}}",
                    json_str("id"),
                    json_str(id),
                    json_str("error"),
                    json_str(&err.to_string()),
                    json_str("fragments")
                );
                continue;
            }
        };
        let frags: Vec<String> = cut
            .iter()
            .map(|fr| {
                format!(
                    "{{{}: {}, {}: {}, {}: {}}}",
                    json_str("watson"),
                    json_str(&fr.watson),
                    json_str("crick"),
                    json_str(&fr.crick),
                    json_str("ovhg"),
                    fr.ovhg
                )
            })
            .collect();
        println!(
            "{{{}: {}, {}: [{}]}}",
            json_str("id"),
            json_str(id),
            json_str("fragments"),
            frags.join(", ")
        );
    }
    Ok(())
}

/// The polylinker-bench adapter.
///
/// The bench is meant to be run against any tool, so the interface it asks of a
/// tool is deliberately the smallest thing that works: tab-separated lines in,
/// tab-separated lines out, no JSON parser required on this side. Anyone
/// wanting to score SnapGene, Benchling or UGENE writes the same twenty lines.
///
/// ```text
/// pl bench-adapter --capabilities        -> the operations this tool answers
/// pl bench-adapter                       -> reads cases on stdin, answers on stdout
/// ```
///
/// Each input line is `id \t operation \t topology \t sequence [\t key=value]...`
/// and each output line is `id \t key=value...`, or `id \t unsupported` for a
/// case this tool cannot attempt. Saying *unsupported* is a first-class answer:
/// a benchmark that lets a tool quietly skip what it cannot do measures nothing.
fn cmd_bench_adapter(args: &[String]) -> Result<(), String> {
    let a = parse_args(args, &[], &["capabilities"])?;

    if a.has("capabilities") {
        println!("identity");
        println!("digest");
        println!("pcr");
        println!("assembly");
        return Ok(());
    }

    let mut input = String::new();
    std::io::Read::read_to_string(&mut std::io::stdin(), &mut input).map_err(|e| e.to_string())?;

    for line in input.lines() {
        let line = line.trim_end_matches(['\r', '\n']);
        if line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 4 {
            continue;
        }
        let (id, operation, topology, seq) = (f[0], f[1], f[2], f[3]);
        let params: Vec<(&str, &str)> = f[4..].iter().filter_map(|kv| kv.split_once('=')).collect();
        let param = |k: &str| params.iter().find(|(pk, _)| *pk == k).map(|(_, v)| *v);

        let circular = topology == "circular";
        let upper = seq.to_ascii_uppercase();

        match operation {
            "identity" => {
                let rc = String::from_utf8_lossy(&pl_core::reverse_complement(upper.as_bytes()))
                    .into_owned();
                if circular {
                    match pl_core::cdseguid(&upper, &rc) {
                        Ok(v) => println!("{id}\tcdseguid={v}"),
                        Err(e) => println!("{id}\terror={e}"),
                    }
                } else {
                    let ld = pl_core::ldseguid(&upper, &rc);
                    let ls = pl_core::lsseguid(&upper);
                    match (ld, ls) {
                        (Ok(d), Ok(s)) => println!("{id}\tldseguid={d}\tlsseguid={s}"),
                        (Err(e), _) | (_, Err(e)) => println!("{id}\terror={e}"),
                    }
                }
            }
            "assembly" => {
                // Fragments arrive comma-separated in the sequence column.
                let method = param("method").unwrap_or("homologous");
                if method != "homologous" {
                    println!("{id}	unsupported");
                    continue;
                }
                let limit: usize = param("min_homology")
                    .and_then(|v| v.parse().ok())
                    .unwrap_or(25);
                let frags: Vec<pl_clone::Dseq> = upper
                    .split(',')
                    .filter(|s| !s.is_empty())
                    .map(|s| pl_clone::Dseq::new(s, false))
                    .collect();
                let opts = pl_clone::assembly::Options {
                    limit,
                    ..Default::default()
                };
                match pl_clone::assembly::assemble(&frags, circular, opts) {
                    Err(e) => println!("{id}	error={e}"),
                    Ok(products) => match products.len() {
                        0 => println!("{id}	error=no assembly"),
                        // More than one distinct product is a real answer about
                        // the reaction, not a tie to be broken silently.
                        1 => {
                            let p = &products[0];
                            match p.checksum() {
                                Some(c) => {
                                    println!("{id}	cdseguid={c}	length={}", p.seq.watson.len())
                                }
                                None => println!("{id}	error=product is not plain ACGT"),
                            }
                        }
                        n => println!("{id}	error={n} distinct products"),
                    },
                }
            }
            "digest" => {
                let Some(name) = param("enzyme") else {
                    println!("{id}\terror=no enzyme given");
                    continue;
                };
                match pl_enzymes::by_name(name) {
                    None => println!("{id}\tunsupported"),
                    Some(e) => {
                        let topo = if circular {
                            pl_core::Topology::Circular
                        } else {
                            pl_core::Topology::Linear
                        };
                        let pos = pl_enzymes::cut_positions(upper.as_bytes(), topo, e);
                        let list: Vec<String> = pos.iter().map(u64::to_string).collect();
                        println!(
                            "{id}\tcut_positions={}\tcut_count={}",
                            list.join(","),
                            pos.len()
                        );
                    }
                }
            }
            "pcr" => {
                let (Some(fwd), Some(rev)) = (param("forward_primer"), param("reverse_primer"))
                else {
                    println!("{id}\terror=missing a primer");
                    continue;
                };
                let template = pl_clone::Dseq::new(&upper, circular);
                match pl_clone::pcr(fwd, rev, &template) {
                    Err(e) => println!("{id}\terror={e}"),
                    Ok(product) => {
                        let w = &product.watson;
                        let rc =
                            String::from_utf8_lossy(&pl_core::reverse_complement(w.as_bytes()))
                                .into_owned();
                        match pl_core::ldseguid(w, &rc) {
                            Ok(v) => {
                                println!("{id}\tproduct_length={}\tldseguid={v}", w.len())
                            }
                            Err(e) => println!("{id}\terror={e}"),
                        }
                    }
                }
            }
            _ => println!("{id}\tunsupported"),
        }
    }
    Ok(())
}

/// Minimal reader for `[{"label": "..", "seq": ".."}, ...]`.
///
/// Hand-rolled to keep the binary dependency-free. It only has to survive the
/// cross-check harness's own output, which is generated rather than typed.
/// `pl seqstat` -- what a sequence is made of, and what its CDSs weigh.
///
/// # Why the protein half is here and not under `orfs`
///
/// `pl orfs` answers "where could a protein start"; this answers "what is the
/// protein". They are different questions with different failure modes, and the
/// numbers here -- mass, pI, extinction -- are the ones a cloner needs *after*
/// deciding the reading is real, which is why they do not belong in the same
/// table as a six-frame scan.
///
/// # Every number is printed with what it was computed from
///
/// Not a style choice. `pl-seqstat`'s own header lists the three numbers this
/// field gets wrong by hiding a denominator, and a printer that drops the
/// denominator reintroduces every one of them. So: a GC fraction prints the
/// bases it is over, a mass that skipped a residue prints how many, and a
/// `gravy` averaged over a subset prints the size of the subset.
fn cmd_seqstat(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &["seq", "window", "step", "table", "min-repeat", "min-run"],
        &[
            "protein",
            "codon",
            "repeats",
            "initiation",
            "cpg",
            "terminators",
            "json",
            "stdin-json",
            "circular",
        ],
    )?;

    let table: u8 = match a.get("table") {
        Some(v) => v.parse().map_err(|e| format!("--table: {e}"))?,
        None => 1,
    };
    let code = pl_core::translate::table(table)
        .ok_or_else(|| format!("--table {table}: not an NCBI genetic code"))?;
    let min_repeat: usize = match a.get("min-repeat") {
        Some(v) => v.parse().map_err(|e| format!("--min-repeat: {e}"))?,
        // 20 bp is where RecA-dependent deletion between direct repeats starts
        // being reported in E. coli; shorter than that and every plasmid is a
        // page of findings.
        None => 20,
    };
    let min_run: usize = match a.get("min-run") {
        Some(v) => v.parse().map_err(|e| format!("--min-run: {e}"))?,
        None => 8,
    };

    let window: usize = match a.get("window") {
        Some(v) => v.parse().map_err(|e| format!("--window: {e}"))?,
        None => 0,
    };
    let step: usize = match a.get("step") {
        Some(v) => v.parse().map_err(|e| format!("--step: {e}"))?,
        // A step nobody chose follows the window, which is the non-overlapping
        // walk; defaulting it to 1 would make `--window 500` on a 5 Mb genome
        // print five million rows.
        None => window.max(1),
    };

    // One process, many sequences: the differential in
    // `reference/python/tests/xcheck_seqstat.py` feeds thousands through here,
    // and a process per sequence would make that test too slow to keep.
    if a.has("stdin-json") {
        let mut input = String::new();
        std::io::Read::read_to_string(&mut std::io::stdin(), &mut input)
            .map_err(|e| e.to_string())?;
        for (label, seq) in parse_label_seq_json(&input)? {
            if a.has("protein") {
                println!("{}", protein_json(&label, seq.as_bytes()));
            } else {
                println!("{}", composition_json(&label, seq.as_bytes()));
            }
        }
        return Ok(());
    }

    // A sequence given straight on the command line.
    if let Some(seq) = a.get("seq") {
        let seq = seq.to_string();
        if a.has("cpg") {
            print_cpg("--seq", seq.as_bytes(), a.has("circular"));
            return Ok(());
        }
        if a.has("terminators") {
            print_terminators("--seq", seq.as_bytes());
            return Ok(());
        }
        if a.has("codon") {
            print_codon("--seq", seq.as_bytes(), code);
            return Ok(());
        }
        if a.has("repeats") {
            print_repeats("--seq", seq.as_bytes(), min_repeat, min_run);
            return Ok(());
        }
        if a.has("protein") {
            if a.has("json") {
                println!("{}", protein_json("--seq", seq.as_bytes()));
            } else {
                print_protein("--seq", seq.as_bytes());
            }
        } else if a.has("json") {
            println!("{}", composition_json("--seq", seq.as_bytes()));
        } else {
            print_composition("--seq", seq.as_bytes(), window, step, a.has("circular"));
        }
        return Ok(());
    }

    if a.files.is_empty() {
        return Err("give a file, or --seq <SEQUENCE>".into());
    }

    for path in &a.files {
        let data = read(path)?;
        let (mol, _fmt, _report) =
            load_with_report(&data).map_err(|e| format!("{}: {e}", path.display()))?;
        let name = path.display().to_string();
        let seq = &mol.seq[..];
        let circular = a.has("circular") || mol.topology == pl_core::Topology::Circular;

        if a.has("cpg") {
            print_cpg(&name, seq, circular);
        } else if a.has("terminators") {
            print_terminators(&name, seq);
        } else if a.has("initiation") {
            print_initiation(&name, &mol);
        } else if a.has("codon") {
            print_codon_of_molecule(&name, &mol, code);
        } else if a.has("repeats") {
            print_repeats(&name, seq, min_repeat, min_run);
        } else if a.has("json") {
            println!("{}", composition_json(&name, seq));
        } else {
            print_composition(&name, seq, window, step, circular);
        }
    }
    Ok(())
}

/// The context every annotated CDS starts in, for a person.
///
/// Forward-strand CDSs only, and said rather than silently skipped. The
/// upstream of a reverse-strand feature is downstream in the stored sequence,
/// so reading `start - 3` there would report the context of the wrong end --
/// a bug that produces plausible bases and is invisible without the sequence
/// in front of you. Doing it properly means reverse-complementing the region
/// first, which belongs with the code that already knows how, not here.
fn print_initiation(label: &str, mol: &pl_core::Molecule) {
    use pl_seqstat::initiation::{kozak, shine_dalgarno, KozakStrength};
    println!("{label}");
    let seq = &mol.seq[..];
    let mut seen = 0usize;
    let mut skipped = 0usize;
    let mut truncated = 0usize;
    for f in &mol.features {
        if !f.kind.eq_ignore_ascii_case("CDS") {
            continue;
        }
        if f.strand.is_reverse() {
            skipped += 1;
            continue;
        }
        // A `/codon_start` of 2 or 3 says the first codon of the protein
        // begins inside the annotated region, which is how a file states that
        // the CDS's 5' end was cut off. There is then no start codon here and
        // no initiation site to read a context for: the real one is outside
        // the record. Reporting `f.start()`'s context anyway would print six
        // plausible upstream bases and a Kozak verdict for a site that does
        // not exist, which is worse than printing nothing -- so it is said,
        // the same way the reverse-strand skip is said.
        // A `/codon_start` of 2 or 3 says the first codon of the protein
        // begins inside the annotated region, which is how a file states that
        // the CDS's 5' end was cut off. There is then no start codon here and
        // no initiation site to read a context for: the real one is outside
        // the record. Reporting `f.start()`'s context anyway would print six
        // plausible upstream bases and a Kozak verdict for a site that does
        // not exist, which is worse than printing nothing -- so it is said,
        // the same way the reverse-strand skip is said.
        if matches!(
            f.qualifier("codon_start")
                .and_then(|v| v.trim().parse::<u8>().ok()),
            Some(2) | Some(3)
        ) {
            truncated += 1;
            continue;
        }
        // `start()` is 1-based in this tree; the modules take a 0-based offset.
        let start = f.start().saturating_sub(1) as usize;
        seen += 1;
        println!();
        println!(
            "  {} at {}",
            if f.name.is_empty() {
                "(unnamed CDS)"
            } else {
                &f.name
            },
            f.start()
        );
        match kozak(seq, start) {
            Some(k) => {
                println!(
                    "    {:>14}  {}",
                    "context -6..+4",
                    String::from_utf8_lossy(&k.context)
                );
                let show = |b: Option<u8>| match b {
                    Some(v) => (v as char).to_string(),
                    None => "not in this record".to_string(),
                };
                println!("    {:>14}  {}", "-3", show(k.minus_three));
                println!("    {:>14}  {}", "+4", show(k.plus_four));
                match k.strength {
                    Some(KozakStrength::Strong) => {
                        println!("    {:>14}  strong -- purine at -3 and G at +4", "Kozak")
                    }
                    Some(KozakStrength::Adequate) => {
                        println!("    {:>14}  adequate -- one of the two", "Kozak")
                    }
                    Some(KozakStrength::Weak) => {
                        println!("    {:>14}  weak -- neither", "Kozak")
                    }
                    // Unknown, not weak: the 5' UTR is simply not in the file.
                    None => println!(
                        "    {:>14}  unknown -- the bases before it are not in this record",
                        "Kozak"
                    ),
                }
            }
            None => println!("    start is past the end of the sequence"),
        }
        match shine_dalgarno(seq, start, 20) {
            Some(r) => println!(
                "    {:>14}  {}/6 to AGGAGG at {}, {} bp before the start{}",
                "Shine-Dalgarno",
                r.matches,
                r.at + 1,
                r.spacing,
                if (5..=9).contains(&r.spacing) {
                    ""
                } else {
                    "  (outside the 5-9 bp that works in E. coli)"
                }
            ),
            None => println!(
                "    {:>14}  no upstream sequence in this record to search",
                "Shine-Dalgarno"
            ),
        }
    }
    if seen == 0 && skipped == 0 && truncated == 0 {
        println!("  no CDS feature to read a context for");
    }
    if skipped > 0 {
        println!();
        println!(
            "  {skipped} reverse-strand CDS(s) not examined -- their upstream is on the other strand"
        );
    }
    if truncated > 0 {
        println!();
        println!(
            "  {truncated} CDS(s) not examined -- /codon_start says the 5' end is cut off, so \
             the start codon is not in this record"
        );
    }
    println!();
}

/// Codon usage over a file's CDS features, not over its bases.
///
/// # Why this is not `print_codon(&mol.seq)`
///
/// It was, and the number was meaningless. Reading a whole plasmid from base 1
/// in frame 0 treats promoters, an origin and every intergenic base as codons,
/// and reports a codon table and a GC3 for a frame that encodes nothing. A
/// plasmid is not a coding sequence; its CDSs are.
///
/// So the bases come from the annotated CDS features, reverse-complemented
/// where the feature is on the other strand -- a reverse-strand CDS read
/// forwards gives 64 wrong codons that all look like codons -- and trimmed by
/// each feature's own `/codon_start`, which is the frame the file states and
/// was being ignored here: a truncated marker annotated `/codon_start=2` had
/// every one of its codons counted one base out. A molecule with no CDS
/// annotation gets told so, rather than given the frame-0 answer.
fn print_codon_of_molecule(label: &str, mol: &pl_core::Molecule, code: pl_core::translate::Code) {
    // One entry per CDS, each counted in its own frame -- see
    // `CodonUsage::of_parts` for why joining them would be wrong, and
    // `coding_parts` for why the extraction is not open-coded here: this
    // loop was, and it read `/codon_start` nowhere, so a CDS the file says
    // starts at base 2 of its region was counted from base 1 -- every codon
    // of it one base out of frame.
    let (parts, unusable) = pl_sanger::consequence::coding_parts(mol);
    let used = parts.len();

    if used == 0 {
        println!("{label}");
        println!(
            "  no CDS feature, so there is no frame to count codons in.{}",
            if unusable > 0 {
                format!(" {unusable} CDS(s) had coordinates this could not read.")
            } else {
                String::new()
            }
        );
        println!("  (`--seq <SEQUENCE> --codon` counts a sequence you supply in frame.)");
        println!();
        return;
    }

    println!("{label}");
    let total_bp: usize = parts.iter().map(|p| p.len()).sum();
    println!(
        "  over {used} CDS feature(s), {total_bp} bp{}",
        if unusable > 0 {
            format!(" ({unusable} skipped: coordinates this could not read)")
        } else {
            String::new()
        }
    );
    // GC3 the same way: per CDS, then summed, so a ragged annotation cannot
    // shift the third positions of the CDS that follows it.
    let mut third_gc = 0u64;
    let mut third_n = 0u64;
    for part in &parts {
        if let Some(g3) = pl_seqstat::compose::gc3(part, true) {
            third_gc += (g3.fraction * g3.over as f64).round() as u64;
            third_n += g3.over;
        }
    }
    if third_n > 0 {
        println!(
            "  GC3 {:.2}% over {third_n} third position(s)",
            100.0 * third_gc as f64 / third_n as f64
        );
    }
    print_codon_counted(
        "",
        pl_seqstat::codon::CodonUsage::of_parts(&parts, code),
        code,
    );
}

/// CpG content and islands, for a person.
fn print_cpg(label: &str, seq: &[u8], circular: bool) {
    use pl_seqstat::cpg::{islands, Cpg, Criteria};
    let c = Cpg::of(seq, circular);
    println!("{label}");
    println!("  {:>14}  {}", "CpG sites", c.cpg);
    println!(
        "  {:>14}  C {}, G {}, over {} base(s)",
        "composition", c.c, c.g, c.over
    );
    match c.obs_exp {
        // The ratio and its denominator together: `0.21` means nothing
        // without knowing it is CpG x N / (C x G).
        Some(r) => println!(
            "  {:>14}  {r:.3}   (CpG x N / (C x G); below ~0.6 is depleted)",
            "obs/exp"
        ),
        None => println!(
            "  {:>14}  not defined -- no C or no G, so the expectation is zero",
            "obs/exp"
        ),
    }

    // THE CAVEAT THAT DECIDES WHETHER THE ISLAND CALL MEANS ANYTHING.
    //
    // The criteria below exist for vertebrate genomic DNA, which is
    // CpG-depleted to about a fifth of expectation. Unbiased sequence sits at
    // 1.0 -- measured, 0.989/1.031/1.009 for 20 kb of random DNA at 40/50/60%
    // GC -- so on a synthetic construct, which is most of what this program
    // opens, anything at or above 50% GC clears both thresholds for no reason
    // at all. Printing islands without saying this invites reading a property
    // of the thresholds as a property of the plasmid.
    if c.looks_depleted() == Some(false) {
        println!();
        println!("  This sequence is NOT CpG-depleted, so the island criteria below say");
        println!("  little about it. They were written for genomic DNA, where CpG has");
        println!("  eroded to about 0.2; unbiased sequence sits at 1.0 and clears them");
        println!("  anywhere the GC is high enough.");
    }

    let crit = Criteria::default();
    let found = islands(seq, &crit, 10, circular);
    println!();
    if found.is_empty() {
        println!(
            "  no CpG island (Gardiner-Garden & Frommer: >= {} bp, GC > {:.0}%, obs/exp > {})",
            crit.min_len,
            crit.min_gc * 100.0,
            crit.min_obs_exp
        );
    } else {
        println!(
            "  {} CpG island(s), Gardiner-Garden & Frommer (>= {} bp, GC > {:.0}%, obs/exp > {}):",
            found.len(),
            crit.min_len,
            crit.min_gc * 100.0,
            crit.min_obs_exp
        );
        for i in found.iter().take(20) {
            println!(
                "    {:>9}..{:<9} {:>5} bp  GC {:5.1}%  obs/exp {:.2}  {} CpG",
                i.start + 1,
                i.end,
                i.len(),
                i.gc.percent(),
                i.cpg.obs_exp.unwrap_or(0.0),
                i.cpg.cpg
            );
        }
        if found.len() > 20 {
            println!("    ... and {} more", found.len() - 20);
        }
        // Said once, because a reader who compares these edges with a caller
        // that trims flanks will otherwise think one of the two is broken.
        println!(
            "  (edges are window-resolution: an island is reported to about {} bp)",
            crit.min_len
        );
    }
    println!();
}

/// Candidate rho-independent terminators, for a person.
fn print_terminators(label: &str, seq: &[u8]) {
    use pl_seqstat::terminator::{find, Criteria, TAIL_WINDOW};
    let c = Criteria::default();
    let found = find(seq, &c);
    println!("{label}");
    if found.is_empty() {
        println!(
            "  no candidate on this strand (stem {}-{} bp, loop {}-{}, >= {} T in the {} after it)",
            c.min_stem, c.max_stem, c.min_loop, c.max_loop, c.min_tail_t, TAIL_WINDOW
        );
        println!("  a terminator for a gene on the other strand is on the other strand.");
        println!();
        return;
    }
    println!("  {} candidate(s), strongest first:", found.len());
    println!(
        "  {:>9}  {:>5}  {:>5}  {:>3}  {:>6}  {:>6}",
        "at", "stem", "loop", "mm", "stem GC", "tail T"
    );
    for t in found.iter().take(20) {
        println!(
            "  {:>9}  {:>5}  {:>5}  {:>3}  {:>5.0}%  {:>4}/{}",
            t.start + 1,
            t.stem,
            t.loop_len,
            t.stem_mismatch,
            t.stem_gc_fraction() * 100.0,
            t.tail_t,
            TAIL_WINDOW
        );
    }
    if found.len() > 20 {
        println!("  ... and {} more", found.len() - 20);
    }
    // The one thing a reader must not take from this table.
    println!();
    println!("  These are shapes, not strengths: nothing here predicts how much");
    println!("  transcription actually stops. Only this strand was searched.");
    println!();
}

/// The codon-usage table, for a person.
fn print_codon(label: &str, seq: &[u8], code: pl_core::translate::Code) {
    print_codon_counted(label, pl_seqstat::codon::CodonUsage::of(seq, code), code)
}

/// The same table, from a usage that has already been counted.
fn print_codon_counted(
    label: &str,
    u: pl_seqstat::codon::CodonUsage,
    code: pl_core::translate::Code,
) {
    if !label.is_empty() {
        println!("{label}");
    }
    println!("  table {} -- {}", code.id, code.name());
    println!("  {} codon(s) counted", u.counted);
    if u.untranslatable > 0 {
        println!(
            "  {} codon(s) hold an ambiguous base and are in no family",
            u.untranslatable
        );
    }
    if u.trailing_bases > 0 {
        println!(
            "  {} trailing base(s) -- not a multiple of three, so the frame is suspect",
            u.trailing_bases
        );
    }
    if u.counted == 0 {
        println!();
        return;
    }
    println!();
    println!(
        "  {:<6} {:>3} {:>8} {:>10} {:>7}",
        "codon", "aa", "count", "per 1000", "RSCU"
    );
    for r in u.rows(code) {
        if r.count == 0 {
            continue;
        }
        let rscu = match r.rscu {
            Some(v) => format!("{v:7.3}"),
            None => format!("{:>7}", "n/a"),
        };
        println!(
            "  {:<6} {:>3} {:>8} {:>10.2} {}",
            String::from_utf8_lossy(&r.codon),
            r.residue as char,
            r.count,
            r.per_thousand,
            rscu
        );
    }
    // The synonymous choices this sequence avoided. Whether that matters is a
    // property of the host, which this tree deliberately does not model.
    let least = u.least_used(code, 2);
    let avoided: Vec<_> = least
        .iter()
        .filter(|r| r.rscu.unwrap_or(1.0) < 0.5)
        .take(8)
        .collect();
    if !avoided.is_empty() {
        println!();
        println!("  least used, relative to even usage within each family:");
        for r in avoided {
            println!(
                "    {:<6} {} RSCU {:.3}  ({} synonym(s))",
                String::from_utf8_lossy(&r.codon),
                r.residue as char,
                r.rscu.unwrap_or(0.0),
                r.family
            );
        }
        println!("  (what a host makes of them is not modelled here -- no reference set ships)");
    }
    println!();
}

/// Repeats and homopolymers, for a person.
fn print_repeats(label: &str, seq: &[u8], min_repeat: usize, min_run: usize) {
    use pl_seqstat::repeats::{self, Kind};
    println!("{label}");

    let runs = repeats::homopolymer_runs(seq, min_run as u64);
    if runs.is_empty() {
        println!("  no homopolymer run of {min_run} bp or more");
    } else {
        println!("  homopolymer runs of {min_run} bp or more:");
        for r in runs.iter().take(20) {
            println!(
                "    {:>9}..{:<9} {} x{}",
                r.start + 1,
                r.start + r.length,
                r.base as char,
                r.length
            );
        }
        if runs.len() > 20 {
            println!("    ... and {} more", runs.len() - 20);
        }
    }

    // A budget, because a repetitive sequence has quadratically many seed
    // pairs and an unbounded search on one would not return.
    let found = repeats::repeats(seq, min_repeat, 2_000_000);
    let n_direct = found
        .repeats
        .iter()
        .filter(|r| r.kind == Kind::Direct)
        .count();
    let n_inv = found.repeats.len() - n_direct;
    println!();
    println!(
        "  {n_direct} direct and {n_inv} inverted repeat(s) of {min_repeat} bp or more{}",
        if found.capped {
            " (search hit its budget; there may be more)"
        } else {
            ""
        }
    );
    for r in found.repeats.iter().take(20) {
        let what = match r.kind {
            Kind::Direct => "direct  ",
            Kind::Inverted => "inverted",
        };
        let gap = match r.gap() {
            Some(g) => format!("{g} bp apart"),
            None => "overlapping".to_string(),
        };
        println!(
            "    {what} {:>9} and {:>9}  {} bp  {gap}",
            r.first + 1,
            r.second + 1,
            r.length
        );
    }
    if found.repeats.len() > 20 {
        println!("    ... and {} more", found.repeats.len() - 20);
    }
    println!();
}

/// The composition block, as one JSON object.
fn composition_json(label: &str, seq: &[u8]) -> String {
    let c = pl_seqstat::compose::Composition::of(seq);
    let gc = c.gc();
    let mut out = format!(
        "{{{}: {}, {}: {}, {}: {}, {}: {}, {}: {}",
        json_str("label"),
        json_str(label),
        json_str("length"),
        c.length,
        json_str("unambiguous"),
        c.unambiguous,
        json_str("ambiguous"),
        c.ambiguous,
        json_str("other"),
        c.other,
    );
    for b in *b"ACGTUN" {
        out.push_str(&format!(
            ", {}: {}",
            json_str(&(b as char).to_string()),
            c.count(b)
        ));
    }
    match gc {
        // The fraction never travels without the count it is over: a consumer
        // that reads `gc` alone and divides by `length` reinvents the defect.
        Some(g) => out.push_str(&format!(
            ", {}: {:.12}, {}: {}, {}: {}",
            json_str("gc"),
            g.fraction,
            json_str("gc_over"),
            g.over,
            json_str("gc_excluded"),
            g.excluded
        )),
        None => out.push_str(&format!(", {}: null", json_str("gc"))),
    }
    out.push('}');
    out
}

/// The protein block, as one JSON object.
fn protein_json(label: &str, residues: &[u8]) -> String {
    let p = pl_seqstat::protein::ProteinStats::of(residues);
    let num = |v: f64| format!("{v:.12}");
    let mut out = format!(
        "{{{}: {}, {}: {}, {}: {}, {}: {}",
        json_str("label"),
        json_str(label),
        json_str("length"),
        p.length,
        json_str("stops"),
        p.stops,
        json_str("unknown"),
        p.unknown,
    );
    out.push_str(&format!(
        ", {}: {}, {}: {}",
        json_str("average_mass"),
        num(p.average.daltons),
        json_str("unweighed"),
        p.average.unweighed
    ));
    out.push_str(&format!(
        ", {}: {}",
        json_str("monoisotopic_mass"),
        num(p.monoisotopic.daltons)
    ));
    out.push_str(&format!(
        ", {}: {}, {}: {}",
        json_str("extinction_reduced"),
        num(p.extinction.reduced),
        json_str("extinction_cystine"),
        num(p.extinction.cystine)
    ));
    match &p.gravy {
        Some(g) => out.push_str(&format!(
            ", {}: {}, {}: {}",
            json_str("gravy"),
            num(g.value),
            json_str("gravy_over"),
            g.n
        )),
        None => out.push_str(&format!(", {}: null", json_str("gravy"))),
    }
    match p.aliphatic_index {
        Some(v) => out.push_str(&format!(", {}: {}", json_str("aliphatic_index"), num(v))),
        None => out.push_str(&format!(", {}: null", json_str("aliphatic_index"))),
    }
    match p.instability {
        Some(v) => out.push_str(&format!(", {}: {}", json_str("instability"), num(v))),
        None => out.push_str(&format!(", {}: null", json_str("instability"))),
    }
    match p.pi {
        Some(pi) => out.push_str(&format!(
            ", {}: {}, {}: {}",
            json_str("pi"),
            num(pi.ph),
            json_str("pi_at_bound"),
            pi.at_bound
        )),
        None => out.push_str(&format!(", {}: null", json_str("pi"))),
    }
    out.push('}');
    out
}

/// The composition block, for a person.
fn print_composition(label: &str, seq: &[u8], window: usize, step: usize, circular: bool) {
    use pl_seqstat::compose;
    let c = compose::Composition::of(seq);
    println!("{label}");
    println!("  {:>12}  {} bp", "length", c.length);
    for b in *b"ACGT" {
        let n = c.count(b);
        let pct = if c.length > 0 {
            100.0 * n as f64 / c.length as f64
        } else {
            0.0
        };
        println!("  {:>12}  {n:>9}  {pct:5.1}%", (b as char).to_string());
    }
    if c.ambiguous > 0 {
        println!("  {:>12}  {:>9}", "ambiguous", c.ambiguous);
    }
    if c.other > 0 {
        println!("  {:>12}  {:>9}", "not a base", c.other);
    }
    match c.gc() {
        Some(g) => {
            // The count it is over, always. On a masked sequence the two
            // numbers differ and the difference is the whole point.
            println!(
                "  {:>12}  {:8.2}%  over {} base(s){}",
                "GC",
                g.percent(),
                g.over,
                if g.excluded > 0 {
                    format!(", {} of unknown identity excluded", g.excluded)
                } else {
                    String::new()
                }
            );
        }
        None => println!("  {:>12}  no base of known identity", "GC"),
    }
    // NO GC3 HERE, and the absence is the point.
    //
    // Third-position GC is the composition signal that synonymous choice can
    // move, so it only means anything over bases that are read as codons. This
    // printed it for any sequence, computed from base 1 in frame 0 -- on a
    // 3,180 bp plasmid that is 1,060 "third positions" spread across promoters,
    // an origin and two CDSs in different frames, and the 50.47% it reported
    // was arithmetic over nothing. `--codon` reads the CDS features and reports
    // GC3 beside the codon table, where it has a frame behind it.

    if window > 0 {
        let w = compose::skew(seq, window, step, circular);
        if w.is_empty() {
            println!(
                "  skew: a {window} bp window does not fit in {} bp",
                c.length
            );
        } else {
            println!();
            println!(
                "  GC skew, {window} bp windows every {step} bp{}:",
                if circular {
                    ", wrapping the origin"
                } else {
                    ""
                }
            );
            println!("  {:>10}  {:>8}  {:>10}", "start", "skew", "cumulative");
            for row in &w {
                match row.skew {
                    Some(s) => {
                        println!("  {:>10}  {s:8.3}  {:10.3}", row.start + 1, row.cumulative)
                    }
                    None => println!(
                        "  {:>10}  {:>8}  {:10.3}",
                        row.start + 1,
                        "n/a",
                        row.cumulative
                    ),
                }
            }
        }
    }
    println!();
}

/// The protein block, for a person.
fn print_protein(label: &str, residues: &[u8]) {
    let p = pl_seqstat::protein::ProteinStats::of(residues);
    println!("{label}");
    println!("  {:>20}  {} residue(s)", "length", p.length);
    if p.internal_stops() > 0 {
        // Said first and plainly: if there is a stop INSIDE the reading, every
        // number under it describes a protein that is not made. A trailing
        // stop is the opposite -- it is the reading being complete -- so the
        // two are never added together.
        println!(
            "  {:>20}  {} -- the reading is interrupted",
            "internal stop(s)",
            p.internal_stops()
        );
    }
    if p.trailing_stop {
        println!("  {:>20}  yes", "ends in a stop");
    }
    if p.unknown > 0 {
        println!(
            "  {:>20}  {} residue(s) of unknown identity",
            "unknown", p.unknown
        );
    }
    let mass = |m: &pl_seqstat::protein::Mass, what: &str| {
        if m.daltons <= 0.0 {
            return;
        }
        if m.complete() {
            println!("  {:>20}  {:.2} Da", what, m.daltons);
        } else {
            println!(
                "  {:>20}  at least {:.2} Da ({} residue(s) have no measured mass)",
                what, m.daltons, m.unweighed
            );
        }
    };
    mass(&p.average, "average mass");
    mass(&p.monoisotopic, "monoisotopic mass");

    if let Some(pi) = p.pi {
        if pi.at_bound {
            println!(
                "  {:>20}  beyond {:.2} -- outside the pH {:.2}..{:.2} searched",
                "isoelectric point",
                pi.ph,
                pl_seqstat::protein::PI_MIN,
                pl_seqstat::protein::PI_MAX
            );
        } else {
            println!("  {:>20}  {:.2}", "isoelectric point", pi.ph);
        }
    }

    let e = &p.extinction;
    if e.reduced > 0.0 || e.cys >= 2 {
        println!(
            "  {:>20}  {:.0} /M/cm reduced, {:.0} with cystines  (W {}, Y {}, C {})",
            "extinction 280 nm", e.reduced, e.cystine, e.trp, e.tyr, e.cys
        );
        if let Some(a) = e.a280(&p.average, false) {
            println!("  {:>20}  {a:.3}  (1 g/L, cysteines reduced)", "A280");
        }
    } else {
        println!(
            "  {:>20}  none -- no W, Y or cystine, so A280 cannot measure it",
            "extinction 280 nm"
        );
    }

    match &p.gravy {
        Some(g) if g.n == p.length => println!("  {:>20}  {:.3}", "GRAVY", g.value),
        Some(g) => println!(
            "  {:>20}  {:.3}  over {} of {} residue(s)",
            "GRAVY", g.value, g.n, p.length
        ),
        None => {}
    }
    if let Some(v) = p.aliphatic_index {
        println!("  {:>20}  {v:.2}", "aliphatic index");
    }
    match p.instability {
        Some(v) => println!(
            "  {:>20}  {v:.2}  ({})",
            "instability index",
            if v < 40.0 {
                "predicted stable"
            } else {
                "predicted unstable"
            }
        ),
        None => println!(
            "  {:>20}  not computed -- a residue the 1990 survey did not measure",
            "instability index"
        ),
    }
    println!();
}

fn parse_label_seq_json(s: &str) -> Result<Vec<(String, String)>, String> {
    let chars: Vec<char> = s.chars().collect();
    let mut out = Vec::new();
    let mut i = 0;
    let mut key: Option<String> = None;
    let (mut label, mut seq) = (None, None);
    while i < chars.len() {
        match chars[i] {
            '"' => {
                let start = i + 1;
                i += 1;
                while i < chars.len() && chars[i] != '"' {
                    if chars[i] == '\\' {
                        i += 1;
                    }
                    i += 1;
                }
                let text: String = chars[start..i.min(chars.len())].iter().collect();
                match key.take() {
                    Some(k) if k == "label" => label = Some(text),
                    Some(k) if k == "seq" => seq = Some(text),
                    Some(_) => {}
                    None => key = Some(text),
                }
            }
            '}' => {
                if let (Some(l), Some(q)) = (label.take(), seq.take()) {
                    out.push((l, q));
                }
                key = None;
            }
            _ => {}
        }
        i += 1;
    }
    if out.is_empty() {
        return Err("no {label, seq} objects found on stdin".into());
    }
    Ok(out)
}

/// Local date as `(day, month_index, year)`.
///
/// Computed from the system clock without pulling in a date crate: days since
/// the Unix epoch through the civil-calendar algorithm (Howard Hinnant's
/// `civil_from_days`). UTC, which is the right choice for a file header.
fn today() -> (u32, usize, i32) {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    let z = secs.div_euclid(86_400) + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = (doy - (153 * mp + 2) / 5 + 1) as u32;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if m <= 2 { y + 1 } else { y };
    (d, (m - 1) as usize, y as i32)
}

/// `pl mutate` -- which DNA change makes the protein change you asked for.
///
/// The inverse of `pl diff`, and the reason it is a separate verb rather than a
/// flag: `diff` is told a change and reports an effect, this is told an effect
/// and reports the changes. Nothing is written. The output is a list of
/// candidate codons with what each costs, and the screen a digest can read, so
/// the decision stays with whoever is holding the plasmid.
fn cmd_mutate(args: &[String]) -> Result<(), String> {
    let a = parse_args(
        args,
        &["cds", "residue", "to", "table", "window", "max"],
        &["silent", "no-screen", "json"],
    )?;
    if a.files.len() != 1 {
        return Err("give one file: pl mutate <file> --cds NAME --residue N --to A".into());
    }
    let table: u8 = match a.get("table") {
        Some(v) => v.parse().map_err(|e| format!("--table: {e}"))?,
        None => 11,
    };
    let fallback = pl_core::translate::table(table)
        .ok_or_else(|| format!("--table {table}: not an NCBI genetic code"))?;
    let residue: u64 = a
        .get("residue")
        .ok_or("--residue N: which residue to change")?
        .parse()
        .map_err(|e| format!("--residue: {e}"))?;
    // `--silent` and `--to` are the same request spelled two ways -- keep the
    // residue that is there -- so taking both is an instruction with two
    // answers, and guessing which was meant is how a plan for the wrong change
    // gets ordered.
    if a.has("silent") && a.get("to").is_some() {
        return Err("--silent and --to ask for different things; give one".into());
    }
    let window: u64 = match a.get("window") {
        Some(v) => v.parse().map_err(|e| format!("--window: {e}"))?,
        None => 5,
    };
    let max: usize = match a.get("max") {
        Some(v) => v.parse().map_err(|e| format!("--max: {e}"))?,
        None => 6,
    };

    let data = read(&a.files[0])?;
    let (mol, _, report) =
        load_with_report(&data).map_err(|e| format!("{}: {e}", a.files[0].display()))?;
    let label = a.files[0].display().to_string();
    note_first_record_only(&label, &report, "read for its coding regions");

    // Pick the CDS by name, or take the only one. Choosing silently among
    // several would make `--residue 45` mean a different thing depending on
    // which feature the reader happened to think of.
    let span = mol.span();
    let coding: Vec<(&pl_core::Feature, pl_sanger::consequence::Cds)> = mol
        .features
        .iter()
        .filter_map(|f| pl_sanger::consequence::cds_of(f, span).map(|c| (f, c)))
        .collect();
    if coding.is_empty() {
        return Err(format!(
            "{label}: no CDS feature, so there is no protein to change"
        ));
    }
    let (feature, cds) = match a.get("cds") {
        Some(want) => coding
            .iter()
            .find(|(_, c)| c.name.eq_ignore_ascii_case(want))
            .ok_or_else(|| {
                format!(
                    "--cds {want}: this file annotates {}",
                    coding
                        .iter()
                        .map(|(_, c)| c.name.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")
                )
            })?,
        None if coding.len() == 1 => &coding[0],
        None => {
            return Err(format!(
                "--cds NAME: this file annotates {} coding regions ({})",
                coding.len(),
                coding
                    .iter()
                    .map(|(_, c)| c.name.as_str())
                    .collect::<Vec<_>>()
                    .join(", ")
            ))
        }
    };
    // The feature's own `/transl_table` beats `--table`, which is the fallback
    // and says so in the usage line.
    let code = pl_sanger::consequence::code_of(feature, fallback);

    // `--silent` resolves to "the residue that is already there", which the
    // engine reads as a recoding. Resolved here rather than in the engine so
    // that the engine has one request shape and not two.
    let to = match a.get("to") {
        Some(v) => {
            let b = v.as_bytes();
            if b.len() != 1 {
                return Err(format!(
                    "--to {v}: one residue, as a single letter (`*` for a stop)"
                ));
            }
            Some(b[0])
        }
        None if a.has("silent") => None,
        None => return Err("--to A, or --silent to recode without changing the protein".into()),
    };

    let plan = match to {
        Some(t) => pl_mutate::plan(&mol, cds, residue, t, &code),
        None => {
            // Read the residue that is there, then ask for it back.
            let reading = pl_sanger::consequence::coding_sequence(cds, &mol.seq)
                .map_err(|e| format!("{}: {e}", cds.name))?;
            let protein = code.translate_cds(&reading);
            match protein.get(residue.saturating_sub(1) as usize) {
                Some(&aa) => pl_mutate::plan(&mol, cds, residue, aa, &code),
                None => Err(pl_mutate::PlanError::NoSuchResidue {
                    residue,
                    of: protein.len() as u64,
                }),
            }
        }
    }
    .map_err(|e| format!("{}: {e}", cds.name))?;

    let screens: Vec<Vec<pl_mutate::screen::Screen>> = if a.has("no-screen") {
        Vec::new()
    } else {
        plan.candidates
            .iter()
            .take(max)
            .map(|c| pl_mutate::screen::screens(&mol, cds, c, window, code))
            .collect()
    };

    if a.has("json") {
        print_mutate_json(&label, &plan, &screens, max);
    } else {
        print_mutate(&label, &plan, &screens, max, window, a.has("no-screen"));
    }
    Ok(())
}

/// A plan, for a person.
fn print_mutate(
    label: &str,
    plan: &pl_mutate::Plan,
    screens: &[Vec<pl_mutate::screen::Screen>],
    max: usize,
    window: u64,
    no_screen: bool,
) {
    println!("{label}");
    if plan.is_silent() {
        println!(
            "  {}: recode residue {} of {} ({}) without changing the protein",
            plan.cds, plan.residue, plan.residues, plan.from as char
        );
    } else {
        println!(
            "  {}: residue {} of {}, {} -> {}",
            plan.cds, plan.residue, plan.residues, plan.from as char, plan.to as char
        );
    }
    if plan.candidates.is_empty() {
        println!("  no codon change produces that, and none is invented to fill the space.");
        println!();
        return;
    }
    println!();
    println!(
        "  {:<12} {:>5}  {:>6}  {:>8}  effect",
        "codon", "bases", "RSCU", "per 1000"
    );
    for (i, c) in plan.candidates.iter().take(max).enumerate() {
        println!(
            "  {:<12} {:>5}  {:>6}  {:>8.2}  {}{}",
            format!(
                "{} -> {}",
                String::from_utf8_lossy(&c.from),
                String::from_utf8_lossy(&c.to)
            ),
            c.swaps,
            match c.rscu {
                Some(r) => format!("{r:.2}"),
                None => "--".into(),
            },
            c.per_thousand,
            c.effect.as_str(),
            if c.delivers(plan.to) {
                String::new()
            } else {
                format!(
                    "  (does NOT give {}: {})",
                    plan.to as char,
                    match c.residue_after {
                        Some(r) => format!("residue reads {}", r as char),
                        None => "the protein no longer reaches it".into(),
                    }
                )
            }
        );
        println!(
            "  {:<12} at {}",
            "",
            c.edits
                .iter()
                .map(|e| format!(
                    "{}{}>{}",
                    e.at,
                    String::from_utf8_lossy(&e.reference),
                    String::from_utf8_lossy(&e.query)
                ))
                .collect::<Vec<_>>()
                .join(" ")
        );
        if let Some(found) = screens.get(i) {
            match found.first() {
                Some(s) => {
                    let sites = s
                        .clean()
                        .map(|m| m.describe())
                        .collect::<Vec<_>>()
                        .join("; ");
                    match s.recoded {
                        None => println!("  {:<12} screen: {sites} -- no extra bases needed", ""),
                        Some((r, from, to)) => println!(
                            "  {:<12} screen: {sites}, with residue {r} recoded {} -> {} ({} bp apart)",
                            "",
                            String::from_utf8_lossy(&from),
                            String::from_utf8_lossy(&to),
                            s.reach
                        ),
                    }
                }
                None if !no_screen => println!(
                    "  {:<12} screen: none within {window} residue(s) -- sequence to check \
                     this one",
                    ""
                ),
                None => {}
            }
        }
    }
    println!();
    println!(
        "  preference measured over {} codon(s) of this molecule's own CDSs.",
        plan.counted
    );
    println!("  nothing is written; `pl mutate` reports and does not edit.");
    println!();
}

/// A plan, as JSON.
fn print_mutate_json(
    label: &str,
    plan: &pl_mutate::Plan,
    screens: &[Vec<pl_mutate::screen::Screen>],
    max: usize,
) {
    println!("{{");
    println!("  \"file\": {},", json_str(label));
    println!("  \"cds\": {},", json_str(&plan.cds));
    println!("  \"residue\": {},", plan.residue);
    println!("  \"residues\": {},", plan.residues);
    println!(
        "  \"from\": {},",
        json_str(&(plan.from as char).to_string())
    );
    println!("  \"to\": {},", json_str(&(plan.to as char).to_string()));
    println!("  \"silent\": {},", plan.is_silent());
    println!("  \"codons_counted\": {},", plan.counted);
    println!("  \"candidates\": [");
    let shown: Vec<&pl_mutate::Candidate> = plan.candidates.iter().take(max).collect();
    for (i, c) in shown.iter().enumerate() {
        println!("    {{");
        println!(
            "      \"from\": {},",
            json_str(&String::from_utf8_lossy(&c.from))
        );
        println!(
            "      \"to\": {},",
            json_str(&String::from_utf8_lossy(&c.to))
        );
        println!("      \"bases\": {},", c.swaps);
        match c.rscu {
            Some(r) => println!("      \"rscu\": {r:.4},"),
            None => println!("      \"rscu\": null,"),
        }
        println!("      \"per_thousand\": {:.4},", c.per_thousand);
        println!("      \"effect\": {},", json_str(c.effect.as_str()));
        println!("      \"delivers\": {},", c.delivers(plan.to));
        println!("      \"edits\": [");
        for (k, e) in c.edits.iter().enumerate() {
            println!(
                "        {{ \"at\": {}, \"from\": {}, \"to\": {} }}{}",
                e.at,
                json_str(&String::from_utf8_lossy(&e.reference)),
                json_str(&String::from_utf8_lossy(&e.query)),
                if k + 1 == c.edits.len() { "" } else { "," }
            );
        }
        println!("      ],");
        println!("      \"screens\": [");
        let empty: Vec<pl_mutate::screen::Screen> = Vec::new();
        let found = screens.get(i).unwrap_or(&empty);
        for (k, s) in found.iter().enumerate() {
            println!("        {{");
            println!("          \"reach\": {},", s.reach);
            match s.recoded {
                Some((r, from, to)) => println!(
                    "          \"recoded\": {{ \"residue\": {r}, \"from\": {}, \"to\": {} }},",
                    json_str(&String::from_utf8_lossy(&from)),
                    json_str(&String::from_utf8_lossy(&to))
                ),
                None => println!("          \"recoded\": null,"),
            }
            println!("          \"companion\": [");
            for (j, e) in s.companion.iter().enumerate() {
                println!(
                    "            {{ \"at\": {}, \"from\": {}, \"to\": {} }}{}",
                    e.at,
                    json_str(&String::from_utf8_lossy(&e.reference)),
                    json_str(&String::from_utf8_lossy(&e.query)),
                    if j + 1 == s.companion.len() { "" } else { "," }
                );
            }
            println!("          ],");
            println!("          \"sites\": [");
            let clean: Vec<&pl_mutate::screen::Marker> = s.clean().collect();
            for (j, m) in clean.iter().enumerate() {
                println!(
                    "            {{ \"enzyme\": {}, \"gained\": {}, \"at\": {}, \"before\": {}, \"after\": {} }}{}",
                    json_str(m.enzyme.name),
                    m.is_gain(),
                    match m.at {
                        Some(p) => p.to_string(),
                        None => "null".into(),
                    },
                    m.before,
                    m.after,
                    if j + 1 == clean.len() { "" } else { "," }
                );
            }
            println!("          ]");
            println!("        }}{}", if k + 1 == found.len() { "" } else { "," });
        }
        println!("      ]");
        println!("    }}{}", if i + 1 == shown.len() { "" } else { "," });
    }
    println!("  ]");
    println!("}}");
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The run of `///` lines immediately above the item that starts with
    /// `item`, joined into one string.
    ///
    /// Attributes are stepped over, because `#[derive(..)]` sits between a doc
    /// block and its enum and would otherwise cut the block off.
    fn doc_above(src: &str, item: &str) -> String {
        let lines: Vec<&str> = src.lines().collect();
        let at = lines
            .iter()
            .position(|l| l.trim_start().starts_with(item))
            .unwrap_or_else(|| panic!("main.rs no longer declares {item:?}"));
        let mut doc: Vec<&str> = Vec::new();
        let mut i = at;
        while i > 0 {
            i -= 1;
            let t = lines[i].trim_start();
            if let Some(rest) = t.strip_prefix("///") {
                doc.push(rest.trim());
            } else if !t.starts_with("#[") {
                break;
            }
        }
        doc.reverse();
        doc.join(" ")
    }

    /// `cmd_export`'s rationale has to be attached to `cmd_export`.
    ///
    /// PROVEN TO FAIL against the working tree before 2026-08-04, where the
    /// whole "Render each molecule's map to a standalone SVG / SVG rather than
    /// PNG because a map is a figure ... and a raster of it does not" block ran
    /// unbroken into `/// Which cutters pl export puts on the figure` and
    /// attached to `enum Sites`, leaving `fn cmd_export` with no doc at all.
    /// Observed failure: `fn cmd_export carries no doc comment at all`.
    ///
    /// Two defects in one, which is why both halves are asserted. The rationale
    /// documented the wrong item — `Sites` is a four-variant filter enum and
    /// says nothing about output formats — and it argued AGAINST a format that
    /// had shipped hours earlier, while the usage line eleven hundred lines
    /// above already advertised "SVG, PDF, EPS or PNG". `Sites` is private, so
    /// no rustdoc reader would ever have seen the join; only somebody reading
    /// the source would, and they would have read it as settled policy.
    ///
    /// The format list is taken from the usage line rather than written out
    /// here, so a fifth format added to `pl --help` and not to the doc fails.
    ///
    /// # The help text, added 2026-08-04
    ///
    /// The doc comment above `cmd_export` is for somebody reading the source.
    /// A USER reads `pl --help`, and that half was unpinned: the usage line
    /// advertised "SVG, PDF, EPS or PNG" while EXPORT OPTIONS listed `--pdf`
    /// and `--eps` and stopped. `--png` and `--dpi` were accepted, validated
    /// (72..=2400, refused without `--png`) and undocumented, so the only way
    /// to learn the flag that writes the format the usage line advertises was
    /// to read `parse_args`. PROVEN TO FAIL against that tree, verbatim:
    ///
    /// ```text
    /// cmd_export accepts flags `pl --help`'s EXPORT OPTIONS block does not
    /// document: ["--dpi", "--png"]
    /// ```
    ///
    /// The flag list is read out of `cmd_export`'s own `parse_args` call
    /// rather than written out here, for the same reason the format list comes
    /// off the usage line: a flag added to the parser and not to the help is
    /// the defect, and enumerating them here would just be a third copy to go
    /// stale.
    #[test]
    fn the_export_rationale_is_attached_to_the_export_verb() {
        const SRC: &str = include_str!("main.rs");

        let export = doc_above(SRC, "fn cmd_export(");
        assert!(
            !export.is_empty(),
            "fn cmd_export carries no doc comment at all"
        );

        // The user-facing list and the source reader's list have to name the
        // same formats. `find` takes the usage line, which is the first
        // occurrence in the file.
        let usage = SRC
            .lines()
            .find(|l| l.contains("pl export "))
            .expect("main.rs no longer has a `pl export` usage line");
        let shouted = export.to_uppercase();
        for fmt in ["SVG", "PDF", "EPS", "PNG"] {
            assert!(
                usage.contains(fmt),
                "the usage line no longer advertises {fmt}: {usage:?}"
            );
            assert!(
                shouted.contains(fmt),
                "`pl --help` advertises {fmt} and cmd_export's doc does not \
                 mention it"
            );
        }
        // The rules that exist only for the raster format, and only in this
        // function.
        assert!(
            export.contains("--dpi"),
            "cmd_export's doc says nothing about --dpi, which it is the only \
             verb to accept and which it refuses rather than clamps"
        );

        // The user's half. Every flag the parser accepts has to appear in the
        // block a user reads, taken from `parse_args` rather than listed here
        // so a flag added to one and not the other is what fails.
        let call = SRC
            .split_once("fn cmd_export(")
            .expect("cmd_export is still in this file")
            .1;
        let call = &call[..call.find(")?;").expect("cmd_export still calls parse_args")];
        let flags: Vec<&str> = call
            .split('"')
            .skip(1)
            .step_by(2)
            .filter(|s| *s != "args")
            .collect();
        assert!(
            flags.len() > 10,
            "cmd_export's parse_args call no longer reads as a list of flag \
             names, so this assertion is measuring nothing: {flags:?}"
        );

        // EXPORT OPTIONS runs from its heading to the next one; every line in
        // between is indented and the headings are not.
        let block: String = USAGE
            .lines()
            .skip_while(|l| *l != "EXPORT OPTIONS:")
            .skip(1)
            .take_while(|l| l.starts_with(' '))
            .collect::<Vec<_>>()
            .join("\n");
        assert!(
            !block.is_empty(),
            "`pl --help` no longer has an EXPORT OPTIONS block"
        );
        // One-character names are the short spelling, `-o`; everything else is
        // long, `--outdir`.
        let missing: Vec<String> = flags
            .iter()
            .map(|f| {
                if f.len() == 1 {
                    format!("-{f}")
                } else {
                    format!("--{f}")
                }
            })
            .filter(|f| !block.contains(f.as_str()))
            .collect();
        assert!(
            missing.is_empty(),
            "cmd_export accepts flags `pl --help`'s EXPORT OPTIONS block does \
             not document: {missing:?}"
        );

        // ...and the enum keeps its one line about cutters, with none of the
        // above having leaked back onto it.
        let sites = doc_above(SRC, "enum Sites {");
        assert_eq!(
            sites, "Which cutters `pl export` puts on the figure.",
            "enum Sites has picked up doc text that is not about cutters"
        );
    }

    /// Every verb's description starts in the same column of `pl --help`.
    ///
    /// A whole-program help text is read as a table, and one line a few spaces
    /// out reads as a different column rather than as a typo. It drifts
    /// silently because each line is written next to the verb it documents and
    /// never next to the one above it: `pl diff` landed its description at
    /// column 42 and `pl digest`'s `--absent-from` continuation at 45, and
    /// both looked right in their own diffs.
    ///
    /// The column is read off the text rather than written here, so adding a
    /// verb cannot make this test stale -- it can only make it fail.
    #[test]
    fn every_usage_line_starts_its_description_in_the_same_column() {
        // The usage block only: `GLOBAL:` and the option blocks below it are a
        // different table with its own column.
        // Everything above the first all-caps block header. Below it the
        // option blocks indent their prose to a column of their own, which is
        // a different table and not drift.
        let header = |l: &str| {
            l.ends_with(':')
                && !l.starts_with(' ')
                && l.chars()
                    .all(|c| c.is_ascii_uppercase() || c == ' ' || c == ':')
        };
        let body: Vec<&str> = USAGE
            .lines()
            .skip_while(|l| !header(l))
            .skip(1)
            .take_while(|l| !header(l))
            .collect();
        assert!(
            body.len() > 20,
            "the usage block must survive the cut: {} line(s)",
            body.len()
        );
        let mut cols: std::collections::BTreeMap<usize, Vec<&str>> =
            std::collections::BTreeMap::new();
        for line in body {
            // A verb line, or a continuation indented to the args column and
            // beginning with an argument rather than with prose.
            let is_verb = line.starts_with("    pl ");
            // A continuation sits exactly at the args column -- character 16
            // is the first non-space -- and begins with an argument. Prose
            // indented further belongs to a block below.
            let is_cont = line.len() > 15
                && line.starts_with("               ")
                && !line[15..].starts_with(' ')
                && line[15..].starts_with(['[', '<', '-']);
            if !(is_verb || is_cont) {
                continue;
            }
            // The description begins after the LAST run of two or more spaces.
            let Some(gap) = line.rfind("  ") else {
                continue;
            };
            let start = line[gap..]
                .find(|c: char| c != ' ')
                .map(|k| gap + k)
                .unwrap_or(line.len());
            if start >= line.len() {
                continue;
            }
            cols.entry(start).or_default().push(line);
        }
        assert!(
            cols.len() == 1,
            "every description must start in one column; found {:?}",
            cols.iter()
                .map(|(c, ls)| (c, ls.len(), ls.first().copied()))
                .collect::<Vec<_>>()
        );
    }

    /// `pl --help`'s GLOBAL entry for `--json` names every verb that takes the
    /// flag, and no verb that refuses it.
    ///
    /// Sibling of [`the_export_rationale_is_attached_to_the_export_verb`], for
    /// the one option that is documented once for the whole program instead of
    /// under its verb. There is no INFO OPTIONS block to hang it on, so that
    /// entry is the only place `pl --help` says which verbs answer `--json`.
    /// It was written on 2026-07-26 naming info and digest, and was never
    /// re-read as other verbs came to accept the flag -- each of which either
    /// answered `--json` or refused it as an unknown option, with the help
    /// text saying nothing either way. PROVEN TO FAIL on 2026-09-03 against
    /// the line `--json    machine-readable output (info, digest)`, verbatim:
    ///
    /// ```text
    /// verbs that accept --json and `pl --help`'s GLOBAL entry does not name:
    /// ["find-motif", "find", "library", "tm", "goldengate", "sanger", "orfs",
    /// "primers", "design", "trace"]
    /// ```
    ///
    /// Which verbs take the flag is read out of each `cmd_*`'s own
    /// `parse_args` call, and which verb a `cmd_*` is comes from `main`'s
    /// dispatch table, rather than either being listed here: a verb that gains
    /// the flag and not the mention is the defect, and a list in this comment
    /// would be a third copy to go stale.
    #[test]
    fn the_global_json_entry_names_every_verb_that_takes_it() {
        const SRC: &str = include_str!("main.rs");

        // Every verb, and the subset whose `parse_args` call accepts `json`.
        // A verb that never calls `parse_args` takes no options at all.
        let mut verbs: Vec<String> = Vec::new();
        let mut json: Vec<String> = Vec::new();
        for line in SRC.lines().filter(|l| l.starts_with("fn cmd_")) {
            let name = &line["fn ".len()..line.find('(').expect("a fn has a parameter list")];
            let verb = name["cmd_".len()..].replace('_', "-");
            // `cmd_find_motif` is `find-motif` because `main` says so, not
            // because of the underscore rule; pin the mapping to the table.
            let dispatch = SRC
                .lines()
                .find(|l| l.contains(&format!("=> {name}(rest)")))
                .unwrap_or_else(|| panic!("main() no longer dispatches to {name}"));
            assert!(
                dispatch.contains(&format!("\"{verb}\"")),
                "{name} is not dispatched as `{verb}`: {dispatch:?}"
            );
            // EVERY verb parses its arguments, which is what makes the second
            // half of the GLOBAL sentence -- "every other verb refuses it as
            // an unknown option" -- a fact rather than a hope. `cmd_licences`
            // and `cmd_cut_adapter` bound `_args` and looked at nothing until
            // 2026-09-03, so `pl licences --json` printed the licence text and
            // exited 0. The check above cannot see that: a verb that never
            // calls `parse_args` simply reports "no json", which is
            // indistinguishable here from one that refuses it.
            let body = body_of(SRC, &format!("fn {name}("));
            assert!(
                body.contains("parse_args("),
                "{name} never calls parse_args, so `pl {verb} --anything` is \
                 accepted in silence -- and `pl --help`'s GLOBAL entry says \
                 every verb it does not list refuses --json"
            );
            let takes_json = body.split_once("parse_args(").is_some_and(|(_, call)| {
                let call = &call[..call.find(")?;").expect("parse_args is called with `?`")];
                call.split('"').skip(1).step_by(2).any(|s| s == "json")
            });
            if takes_json {
                json.push(verb.clone());
            }
            verbs.push(verb);
        }
        assert!(
            json.iter().any(|v| v == "info") && verbs.len() > json.len(),
            "the source scan no longer separates verbs that take --json from \
             verbs that refuse it, so this test is measuring nothing: {json:?} \
             of {verbs:?}"
        );

        // GLOBAL runs from its heading to the next unindented line, like
        // EXPORT OPTIONS above. Verbs are matched as whole words, so `find`
        // cannot pass on the strength of `find-motif`.
        let block: String = USAGE
            .lines()
            .skip_while(|l| *l != "GLOBAL:")
            .skip(1)
            .take_while(|l| l.starts_with(' '))
            .collect::<Vec<_>>()
            .join("\n");
        assert!(
            block.contains("--json"),
            "`pl --help` no longer documents --json under GLOBAL: {block:?}"
        );
        let words: Vec<&str> = block
            .split(|c: char| c.is_whitespace() || matches!(c, ',' | '.' | ';' | ':' | '(' | ')'))
            .filter(|w| !w.is_empty())
            .collect();
        let missing: Vec<&str> = json
            .iter()
            .map(String::as_str)
            .filter(|v| !words.contains(v))
            .collect();
        assert!(
            missing.is_empty(),
            "verbs that accept --json and `pl --help`'s GLOBAL entry does not \
             name: {missing:?}"
        );
        let overclaimed: Vec<&str> = words
            .iter()
            .copied()
            .filter(|w| verbs.iter().any(|v| v == w) && !json.iter().any(|v| v == w))
            .collect();
        assert!(
            overclaimed.is_empty(),
            "`pl --help`'s GLOBAL entry names verbs that refuse --json as an \
             unknown option: {overclaimed:?}"
        );
    }

    #[test]
    fn flags_parse_in_both_spellings() {
        let a = parse_args(
            &[
                "x.dna".into(),
                "--to".into(),
                "fasta".into(),
                "--outdir=out".into(),
                "--stdout".into(),
            ],
            &["to", "outdir"],
            &["stdout"],
        )
        .unwrap();
        assert_eq!(a.files.len(), 1);
        assert_eq!(a.get("to"), Some("fasta"));
        assert_eq!(a.get("outdir"), Some("out"));
        assert!(a.has("stdout"));
    }

    #[test]
    fn repeated_flags_all_survive() {
        let a = parse_args(
            &[
                "--enzyme".into(),
                "EcoRI".into(),
                "--enzyme".into(),
                "BamHI".into(),
            ],
            &["enzyme"],
            &[],
        )
        .unwrap();
        assert_eq!(a.get_all("enzyme"), vec!["EcoRI", "BamHI"]);
    }

    #[test]
    fn a_valued_flag_without_its_value_is_an_error() {
        assert!(parse_args(&["--to".into()], &["to"], &[]).is_err());
    }

    #[test]
    fn an_option_the_verb_does_not_know_is_an_error_not_a_silent_default() {
        // `pl orfs plasmid.gb --min-a 50`: "min-a" became a flag nobody reads
        // and "50" a positional that `a.files.first()` threw away, so `min_aa`
        // stayed at the default 30 and every 30-49 aa ORF the user had just
        // asked to exclude was printed, exit 0.
        let Err(e) = parse_args(
            &["plasmid.gb".into(), "--min-a".into(), "50".into()],
            &["table", "min-aa", "seq"],
            &["any-start"],
        ) else {
            panic!("--min-a was accepted as if it were an option this verb has");
        };
        assert!(e.contains("--min-a"), "{e}");
        // The reply has to say what the verb does take, or the user is left
        // guessing which of --min-a/--min-aa/--minaa was meant.
        assert!(e.contains("--min-aa"), "{e}");

        // A mistyped *boolean* leaves no stray positional behind, so nothing
        // downstream could ever have noticed it: `pl digest x.gb --uniqe`
        // listed every cut site instead of only the unique cutters.
        assert!(parse_args(
            &["x.gb".into(), "--uniqe".into()],
            &["enzyme"],
            &["unique", "non-cutters", "json"],
        )
        .is_err());
    }

    #[test]
    fn a_flag_the_verb_does_know_is_still_accepted_in_every_spelling() {
        // The control on the check above: rejecting unknown names must not cost
        // us the known ones, in any of the three spellings the parser supports.
        let a = parse_args(
            &[
                "--min-aa".into(),
                "50".into(),
                "--table=11".into(),
                "--any-start".into(),
                "plasmid.gb".into(),
            ],
            &["table", "min-aa", "seq"],
            &["any-start"],
        )
        .unwrap();
        assert_eq!(a.get("min-aa"), Some("50"));
        assert_eq!(a.get("table"), Some("11"));
        assert!(a.has("any-start"));
        assert_eq!(a.files.len(), 1);
    }

    #[test]
    fn a_value_that_looks_like_a_flag_is_still_a_value() {
        // `--name --absent` is a search for the literal text "--absent", not a
        // second option: the value is taken by index, before any name check.
        let a = parse_args(
            &["--name".into(), "--absent".into()],
            &["name"],
            &["absent"],
        )
        .unwrap();
        assert_eq!(a.get("name"), Some("--absent"));
        assert!(!a.has("absent"));
    }

    #[test]
    fn civil_calendar_matches_known_dates() {
        // Sanity-check the epoch and a leap day via the same algorithm.
        fn from_secs(secs: i64) -> (u32, usize, i32) {
            let z = secs.div_euclid(86_400) + 719_468;
            let era = z.div_euclid(146_097);
            let doe = z.rem_euclid(146_097);
            let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
            let y = yoe + era * 400;
            let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
            let mp = (5 * doy + 2) / 153;
            let d = (doy - (153 * mp + 2) / 5 + 1) as u32;
            let m = if mp < 10 { mp + 3 } else { mp - 9 };
            let y = if m <= 2 { y + 1 } else { y };
            (d, (m - 1) as usize, y as i32)
        }
        assert_eq!(from_secs(0), (1, 0, 1970));
        assert_eq!(from_secs(951_782_400), (29, 1, 2000)); // 2000-02-29
        assert_eq!(from_secs(1_774_483_200), (26, 2, 2026)); // 2026-03-26
    }

    #[test]
    fn the_version_carries_the_commit_it_was_built_from() {
        // `docs/RELEASING.md` says the update path is that a user checks when
        // they want to, and that `pl --version` tells them which build they
        // have. That sentence was false for a while: the binary printed
        // "pl 0.1.0" and nothing else, and every build between two releases
        // says 0.1.0. This test is what keeps the document honest.
        let commit = env!("PL_COMMIT");
        assert!(!commit.is_empty());
        // Either a real short hash, or the documented fallback for a source
        // tarball with no .git — never silently blank.
        let core = commit.strip_suffix("-dirty").unwrap_or(commit);
        assert!(
            core == "unknown" || (core.len() >= 7 && core.chars().all(|c| c.is_ascii_hexdigit())),
            "{commit:?} is neither a short hash nor 'unknown'"
        );
    }

    /// The workspace root, from this crate's manifest directory.
    ///
    /// `bins/pl` -> `bins` -> the root. `CARGO_MANIFEST_DIR` is absolute and
    /// baked in at compile time, so the walk below does not depend on which
    /// directory `cargo test` was invoked from.
    fn repo_root() -> std::path::PathBuf {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .and_then(|p| p.parent())
            .expect("bins/pl sits two levels below the workspace root")
            .to_path_buf()
    }

    /// Every `.rs` file at or below `dir`, appended to `out`.
    fn rust_sources(dir: &std::path::Path, out: &mut Vec<std::path::PathBuf>) {
        let entries = std::fs::read_dir(dir).unwrap_or_else(|e| panic!("{}: {e}", dir.display()));
        for entry in entries {
            let path = entry.expect("a readable directory entry").path();
            if path.is_dir() {
                rust_sources(&path, out);
            } else if path.extension().is_some_and(|e| e == "rs") {
                out.push(path);
            }
        }
    }

    /// The `> **Status: pre-release.**` blockquote, `>` markers stripped and
    /// every run of whitespace collapsed to one space.
    ///
    /// Flattened for the same reason [`bins/pl-gui`]'s `flat_notice` is: README
    /// hard-wraps, so every one of the four claims below spans a line break --
    /// "125,788 lines of dependency-free Rust" was split after "lines", and
    /// "1,593 `#[test]` functions" after "and a". A `find` against the raw text
    /// would stop matching the moment a re-wrap moved a word, in silence and in
    /// the passing direction.
    fn status_blockquote(readme: &str) -> String {
        let mut words: Vec<&str> = Vec::new();
        let mut inside = false;
        for line in readme.lines() {
            let Some(rest) = line.strip_prefix('>') else {
                if inside {
                    break;
                }
                continue;
            };
            if rest.trim_start().starts_with("**Status:") {
                inside = true;
            }
            if inside {
                words.extend(rest.split_whitespace());
            }
        }
        words.join(" ")
    }

    /// The number written immediately before `marker`, thousands separators
    /// removed; `None` if `marker` is gone or is not preceded by digits.
    ///
    /// Walking backwards over digits rather than splitting on whitespace is
    /// what lets one helper read both `"across 20 workspace crates"` and
    /// `"a 43-step gate"`, where the number is glued to the marker.
    fn number_before(flat: &str, marker: &str) -> Option<u64> {
        let at = flat.find(marker)?;
        let head = flat[..at].trim_end();
        let digits: String = head
            .chars()
            .rev()
            .take_while(|c| c.is_ascii_digit() || *c == ',')
            .filter(|c| *c != ',')
            .collect();
        if digits.is_empty() {
            return None;
        }
        digits.chars().rev().collect::<String>().parse().ok()
    }

    /// Every count in README's status blockquote is a count of the tree.
    ///
    /// PROVEN TO FAIL against the README in the working tree before this test
    /// existed. Observed failure, verbatim:
    ///
    /// ```text
    /// README's status blockquote is stale in 4 places:
    ///   - claims 125788 before " lines of dependency-free Rust"; the tree has
    ///     128951 (newline bytes in those files, i.e. `wc -l`)
    ///   - claims 119 before " `.rs` files under"; the tree has 120 (*.rs files
    ///     under crates/ and bins/)
    ///   - claims 1593 before " `#[test]` functions"; the tree has 1620 (lines
    ///     matching `^\s*#\[test\]` in those files)
    ///   - claims 43 before "-step gate"; the tree has 44 (lines starting with
    ///     `Step '` in tools/ci.ps1)
    /// ```
    ///
    /// Four false measured claims on the repository's front page, all four
    /// dated "Counted 2026-08-04" -- and all four were true when they were
    /// written that morning. The recount that fixed E31 went stale the same day
    /// it landed, because later work added a crate's worth of code, twenty-odd
    /// tests and five gate steps. That is the argument for this test: a number
    /// nobody recomputes is a number that decays, and the README states these
    /// as measurements, not as impressions.
    ///
    /// THE TRADEOFF, stated so nobody has to rediscover it: this is a live
    /// count, so **every commit that adds a `.rs` line, a `#[test]` or a
    /// `Step` in `tools/ci.ps1` must also edit README.md**, or `cargo test
    /// --workspace --lib --bins` -- `Step 'unit tests'` in `tools/ci.ps1`, and
    /// the same command in `.github/workflows/ci.yml` -- goes red. That is
    /// deliberately annoying. The alternative -- correcting the four numbers
    /// and trusting the next person to recount -- is exactly what was tried on
    /// 2026-08-04 and failed inside a day. The friction is the mechanism, and
    /// the failure message prints the right numbers, so the fix is a copy out
    /// of the test output.
    ///
    /// # The sixth marker, and what the first five could not see
    ///
    /// A pinned number is not a pinned sentence. The marker used to be
    /// `" lines of dependency-free Rust"`, so the digits were recomputed every
    /// run while the adjective in the middle of them was never checked -- and
    /// it was false. The two markers below now differ by about 63%, which is
    /// how much of that one count was never dependency-free at all. It is
    /// taken over `crates/` and `bins/`,
    /// which includes the two members that do take external dependencies:
    /// `bins/pl-gui` (eframe, rfd, egui-phosphor; objc2 on macOS) and `crates/pl-py` (pyo3),
    /// whose own manifest comment calls it "the first crate here with an
    /// external dependency". README contradicted itself about this 57 lines
    /// further down, where "**Zero external dependencies.**" is scoped to
    /// `crates/` + `bins/pl`.
    ///
    /// So the claim was split in two -- all the Rust, and the dependency-free
    /// subset -- and the subset gets its own marker and its own measurement.
    /// **Derived from the manifests, never listed here**: a member counts as
    /// dependency-free when every key in its `[dependencies]`,
    /// `[dev-dependencies]` and `[build-dependencies]` names another member of
    /// this workspace. Adding `serde` to `pl-core` therefore takes that whole
    /// crate out of the subset on the next run, where a hand-written exclusion
    /// list would have kept counting it. The membership of the set is too, so
    /// a third dependency-taking crate fails with a message that says to
    /// re-read the paragraph rather than to copy a new number into it.
    ///
    /// Each measurement is defined here rather than described, because the
    /// test count is the one place where two defensible methods disagree. On
    /// the tree as it stood before this test was added, lines matching
    /// `^\s*#\[test\]` gave 1,619 and bare occurrences of the attribute gave
    /// 1,620; the extra one is prose, `bins/pl-gui/src/session.rs:609` writing
    /// "two `#[test]`s would be two threads" inside a doc comment. So the
    /// line-anchored count is the one that counts test functions, the loose
    /// one drifts with how often people write about tests, and README names
    /// which it used. An unstated method is how the next drift hides.
    ///
    /// `bins/pl` is the home for this because it needs `std::fs` at test time:
    /// `crates/pl-design` and `crates/pl-index` ban that even in tests via
    /// their purity scanners, and an integration test under `tests/` would not
    /// be selected by the gate's `--lib --bins` (that was E17).
    #[test]
    fn the_readme_headline_counts_are_the_counts_in_the_tree() {
        const README: &str = include_str!("../../../README.md");

        let root = repo_root();
        let mut sources = Vec::new();
        for dir in ["crates", "bins"] {
            rust_sources(&root.join(dir), &mut sources);
        }

        let mut lines = 0usize;
        let mut tests = 0usize;
        for path in &sources {
            let text =
                std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
            // Newline BYTES, not `str::lines()`, so this is `wc -l` exactly
            // even for a file with no final newline. Every file in the tree
            // has one today (rustfmt guarantees it), so the two agree; the
            // byte count is the one that keeps agreeing if that changes.
            lines += text.bytes().filter(|b| *b == b'\n').count();
            tests += text
                .lines()
                .filter(|l| l.trim_start().starts_with("#[test]"))
                .count();
        }

        let ci = std::fs::read_to_string(root.join("tools").join("ci.ps1"))
            .expect("tools/ci.ps1 is readable");
        let steps = ci.lines().filter(|l| l.starts_with("Step '")).count();

        // "Workspace crates" is what the manifest says it is, not what happens
        // to have a directory: an unlisted directory under `crates/` is not a
        // workspace member and is not built by anything.
        let manifest =
            std::fs::read_to_string(root.join("Cargo.toml")).expect("Cargo.toml is readable");
        let members: Vec<&str> = manifest
            .lines()
            .skip_while(|l| l.trim() != "members = [")
            .skip(1)
            .take_while(|l| l.trim() != "]")
            .filter_map(|l| l.trim().trim_end_matches(',').strip_prefix('"'))
            .filter_map(|l| l.strip_suffix('"'))
            .collect();
        assert!(!members.is_empty(), "the [workspace] members list is empty");

        // A member's own name, which is what a path dependency on it is spelled
        // as. `pl-core.workspace = true` names a crate in this tree; `pyo3 =
        // "0.29"` does not, and that difference is the whole of the test below.
        let names: Vec<&str> = members
            .iter()
            .map(|m| m.rsplit('/').next().expect("a non-empty member path"))
            .collect();

        // Every dependency key a manifest declares, across `[dependencies]`,
        // `[dev-dependencies]` and `[build-dependencies]`.
        //
        // A key is a line that OPENS with a bare identifier followed by `=` or
        // `.`, which is what skips the continuation lines of the multi-line
        // inline tables in `bins/pl-gui/Cargo.toml` — `"glow",` and `] }` are
        // not dependency names, and counting them as unknown crates would have
        // read as "external" for the wrong reason.
        let dep_keys = |man: &str| -> Vec<String> {
            let mut out = Vec::new();
            let mut in_deps = false;
            for line in man.lines() {
                let l = line.trim();
                if let Some(section) = l.strip_prefix('[').and_then(|s| s.strip_suffix(']')) {
                    in_deps = section.ends_with("dependencies");
                    continue;
                }
                if !in_deps || l.is_empty() || l.starts_with('#') {
                    continue;
                }
                let key: String = l
                    .chars()
                    .take_while(|c| c.is_ascii_alphanumeric() || *c == '-' || *c == '_')
                    .collect();
                let rest = l[key.len()..].trim_start();
                if !key.is_empty() && (rest.starts_with('=') || rest.starts_with('.')) {
                    out.push(key);
                }
            }
            out
        };

        // "Dependency-free" is a property of a crate, not an adjective: a
        // member is dependency-free when every crate it depends on is another
        // member of this workspace. Derived rather than listed, so that adding
        // a dependency to a crate moves its lines out of the count instead of
        // leaving a hand-written exclusion list to go stale.
        let mut free_lines = 0usize;
        let mut with_deps: Vec<&str> = Vec::new();
        for (m, _) in members.iter().zip(names.iter()) {
            let man = std::fs::read_to_string(root.join(m).join("Cargo.toml"))
                .unwrap_or_else(|e| panic!("{m}/Cargo.toml: {e}"));
            let external: Vec<String> = dep_keys(&man)
                .into_iter()
                .filter(|k| !names.contains(&k.as_str()))
                .collect();
            let mut mine = Vec::new();
            rust_sources(&root.join(m), &mut mine);
            let n: usize = mine
                .iter()
                .map(|p| {
                    std::fs::read_to_string(p)
                        .unwrap_or_else(|e| panic!("{}: {e}", p.display()))
                        .bytes()
                        .filter(|b| *b == b'\n')
                        .count()
                })
                .sum();
            if external.is_empty() {
                free_lines += n;
            } else {
                with_deps.push(m);
            }
        }
        assert_eq!(
            with_deps,
            ["crates/pl-py", "bins/pl-gui"],
            "the set of crates that take an external dependency changed; the \
             README paragraph names them and has to be re-read, not just \
             recounted"
        );
        let members = members.len();
        // Counted, not written down. The explanation below said "the 18
        // members" for as long as there were eighteen, and went stale the
        // moment one was added -- inside the very test whose job is to notice
        // numbers going stale.
        let free_members = format!(
            "the same count over the {} members whose every dependency is \
             another member of this workspace",
            members - with_deps.len()
        );

        let flat = status_blockquote(README);
        assert!(
            !flat.is_empty(),
            "README no longer opens with a `> **Status:` blockquote, so none of \
             its headline counts can be checked"
        );

        let mut stale: Vec<String> = Vec::new();
        for (marker, measured, how) in [
            (
                " workspace crates",
                members,
                "members in the root Cargo.toml [workspace]",
            ),
            (
                " lines of Rust",
                lines,
                "newline bytes in those files, i.e. `wc -l`",
            ),
            (" of it dependency-free", free_lines, free_members.as_str()),
            (
                " `.rs` files under",
                sources.len(),
                "*.rs files under crates/ and bins/",
            ),
            (
                " `#[test]` functions",
                tests,
                r"lines matching `^\s*#\[test\]` in those files",
            ),
            (
                "-step gate",
                steps,
                "lines starting with `Step '` in tools/ci.ps1",
            ),
        ] {
            match number_before(&flat, marker) {
                None => stale.push(format!(
                    "the blockquote no longer states a number before {marker:?}; \
                     the tree has {measured} ({how})"
                )),
                Some(claimed) if claimed != measured as u64 => stale.push(format!(
                    "claims {claimed} before {marker:?}; the tree has {measured} ({how})"
                )),
                Some(_) => {}
            }
        }
        assert!(
            stale.is_empty(),
            "README's status blockquote is stale in {} places:\n  - {}",
            stale.len(),
            stale.join("\n  - ")
        );

        // The SEVENTH fact, and the one that was wrong when this check was
        // added: the blockquote also names the two counts in WORDS, and words
        // are invisible to `number_before`. It read "Nineteen of the
        // twenty-one are" while the tree held twenty-one of twenty-three --
        // stale by two crates, in the same paragraph whose whole subject is
        // numbers going stale, because the sentence was prose a test read past
        // rather than a number a test recomputed.
        let free = in_words(members - with_deps.len());
        let pair = format!(
            // Sentence-initial, so the first word is capitalised and the
            // second is not. Spelled by the same function either way: two
            // spellings of one number is how the paragraph drifted in the
            // first place.
            "{}{} of the {} are",
            free[..1].to_uppercase(),
            &free[1..],
            in_words(members)
        );
        assert!(
            flat.contains(&pair),
            "the blockquote should say {pair:?} -- {} of the {members} members \
             take no dependency outside this workspace",
            members - with_deps.len()
        );
    }

    /// A small cardinal, spelled out in lower case. Only as far as the counts
    /// here can reach; anything else is a loud panic rather than a wrong word,
    /// because a silently mis-spelled number in a staleness guard is the defect
    /// the guard exists to catch.
    fn in_words(n: usize) -> String {
        const ONES: [&str; 20] = [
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
        ];
        const TENS: [&str; 10] = [
            "", "", "twenty", "thirty", "forty", "fifty", "sixty", "seventy", "eighty", "ninety",
        ];
        match n {
            0..=19 => ONES[n].to_string(),
            20..=99 if n.is_multiple_of(10) => TENS[n / 10].to_string(),
            20..=99 => format!("{}-{}", TENS[n / 10], ONES[n % 10]),
            _ => panic!("in_words only reaches 99; asked for {n}"),
        }
    }

    /// The byte offset just past the `}` that returns `line` to brace depth
    /// zero, or `None` when the line opens a body it does not close.
    ///
    /// This is the whole of the one-line-step delimiter, and it is its own
    /// function so that the mutation which re-breaks
    /// [`the_step_scanner_reads_a_one_line_step_by_itself`] is one line:
    /// replacing the call in [`scan_gate_steps`] with `let closes_here:
    /// Option<usize> = None;` restores, exactly, the walk-to-the-next-`}`-line
    /// behaviour that shipped at f0e4a6f.
    ///
    /// Depth, not "the first `}`". `Step 'x' { if ($a) { python p.py } }` is a
    /// one-liner whose body closes at the SECOND brace; reading the first one
    /// as the close would leave ` }` as the tail and count that as a
    /// precondition -- the same false exemption this helper exists to remove,
    /// arrived at from the other direction. The `depth > 0` guard means a line
    /// that somehow reaches a `}` before any `{` is reported as unclosed by
    /// the caller (which panics, loudly) rather than as closing at offset zero.
    fn one_line_step_close(line: &str) -> Option<usize> {
        let mut depth = 0usize;
        for (at, c) in line.char_indices() {
            match c {
                '{' => depth += 1,
                '}' if depth > 0 => {
                    depth -= 1;
                    if depth == 0 {
                        // Just past the brace: whatever follows it on this line
                        // is the step's tail, which is where a one-line step's
                        // precondition lives. `len_utf8()` rather than `+ 1`
                        // because `char_indices` yields BYTE offsets and the
                        // caller slices with this one -- `}` is one byte, so
                        // the two agree here, but a step name carrying a
                        // multi-byte character earlier in the line is why the
                        // offset has to be counted in bytes throughout.
                        return Some(at + c.len_utf8());
                    }
                }
                _ => {}
            }
        }
        None
    }

    /// Every gate step in `ci` that invokes `python` without declaring a
    /// precondition -- 1-based line number, and the name inside its quotes --
    /// together with the number of `Step` lines seen in all.
    ///
    /// Taking the file's text instead of reading `tools/ci.ps1` itself is the
    /// same split as `plan_dna`/`write_dna` elsewhere in this crate, and it is
    /// here for the reason spelled out in
    /// [`the_step_scanner_reads_a_one_line_step_by_itself`]: a scanner that can
    /// only ever be pointed at one file is a scanner whose failure mode nobody
    /// has seen. [`every_gate_step_that_needs_python_says_so`] passes it the
    /// real file; the control passes it planted steps whose verdicts are known
    /// in advance, and that is the only one of the two that can fail on the
    /// delimiter.
    ///
    /// # How a step is delimited
    ///
    /// A step opens on a line starting `Step '` and ends where its `{ ... }`
    /// body returns to brace depth zero. `tools/ci.ps1` writes that in two
    /// shapes, and telling them apart is the whole job:
    ///
    /// * **Over several lines** -- 69 of the 73 steps at f0e4a6f. The body is
    ///   indented and the closing brace is not, so the step ends at the next
    ///   line starting `}`. That line is `}` alone when the step declares no
    ///   precondition and `} { ... }` when it declares one.
    /// * **On one line** -- the other four, `tools/ci.ps1:339-344`: `rustfmt`,
    ///   `clippy`, `unit tests` and `release build`. Depth returns to zero on
    ///   the `Step '` line itself, so the step ends where it began, and its
    ///   precondition -- if it has one -- is whatever follows the closing brace
    ///   on that same line.
    ///
    /// Until 2026-08-13 only the first shape was implemented, and the doc here
    /// asserted it as a property of the file ("bodies are indented and `Step`
    /// lines and their closing braces are not"), which was false for four
    /// steps and is why the second bullet had to be discovered rather than
    /// read. What it cost is in the control's doc comment.
    ///
    /// A `Step` that never closes panics rather than being skipped silently,
    /// and the caller floors the step count, so a reformatting that breaks the
    /// delimiter fails a test instead of quietly emptying it.
    fn scan_gate_steps(ci: &str) -> (usize, Vec<(usize, &str)>) {
        let lines: Vec<&str> = ci.lines().collect();

        let mut steps = 0usize;
        let mut naked: Vec<(usize, &str)> = Vec::new();
        for (i, &line) in lines.iter().enumerate() {
            if !line.starts_with("Step '") {
                continue;
            }
            steps += 1;
            let name = line.split('\'').nth(1).unwrap_or("?");

            let closes_here = one_line_step_close(line);
            let (end, tail) = match closes_here {
                // A one-liner delimits itself. Walking forward from here would
                // reach the close of some LATER step and read that step's
                // precondition as this one's.
                Some(at) => (i, &line[at..]),
                None => {
                    let end = (i + 1..lines.len())
                        .find(|j| lines[*j].starts_with('}'))
                        .unwrap_or_else(|| panic!("Step '{name}' at line {} never closes", i + 1));
                    // The closing line is `}` alone, or `} { ... }`; either
                    // way the tail is what follows that brace. Equivalent to
                    // the older `lines[end].trim() != "}"`, and written this
                    // way so both shapes read the precondition out of the same
                    // expression.
                    (end, lines[end].strip_prefix('}').unwrap_or(""))
                }
            };
            let has_precondition = !tail.trim().is_empty();

            // `python` INVOKED, which is a whitespace-delimited token of its
            // own -- not `reference/python/tests/xcheck_png.py`, which is an
            // argument, and not a comment line explaining the mechanism.
            let runs_python = lines[i..=end]
                .iter()
                .filter(|l| !l.trim_start().starts_with('#'))
                .flat_map(|l| l.split_whitespace())
                .any(|t| t == "python");
            if runs_python && !has_precondition {
                naked.push((i + 1, name));
            }
        }

        (steps, naked)
    }

    /// A gate step that shells out to Python is skipped without it, not failed.
    ///
    /// `tools/ci.ps1`'s own header states this as the file's contract: "Steps
    /// that need something the machine may not have -- a corpus, Python
    /// oracles, a wasm target -- are SKIPPED with a reason rather than
    /// failing. A gate that fails for missing optional tooling teaches people
    /// to ignore it." `Step` takes a `$Precondition` scriptblock for exactly
    /// that, and its `catch` turns a missing command into FAIL -- so a step
    /// that invokes `python` and carries no precondition is a red gate on
    /// every Rust-only machine, which is the outcome the mechanism exists to
    /// prevent.
    ///
    /// PROVEN TO FAIL against `tools/ci.ps1` in the working tree of
    /// 2026-08-04. Observed failure, verbatim:
    ///
    /// ```text
    /// 2 gate step(s) run `python` with no precondition, so a machine without
    /// it gets FAIL where the file's header promises SKIP:
    ///   - ci.ps1:351 Step 'zlib streams vs zlib'
    ///   - ci.ps1:780 Step 'release script and its manifest'
    /// ```
    ///
    /// The first was added the same day, alongside three siblings that each
    /// carry one (`HavePy 'PIL'`, `HavePy 'fontTools'`, `HavePy 'resvg_py'`);
    /// its checker imports only stdlib `zlib`, so `HavePy` was inapplicable
    /// and `Have python` was dropped with it. The second predates it and was
    /// already red at HEAD on such a machine.
    ///
    /// A false red, not a false green -- but the whole argument for a local
    /// gate is that a red one means something.
    ///
    /// # What this test can and cannot fail on
    ///
    /// It is an audit of one file on disk: it fails when `tools/ci.ps1`
    /// acquires a naked `python` step, and `assert!(steps > 30)` fails when the
    /// delimiter stops finding steps at all. It does NOT exercise the
    /// delimiter's edge, because the file it reads does not currently contain
    /// the shape that breaks it -- at f0e4a6f the mis-delimited one-liners are
    /// `rustfmt`, `clippy`, `unit tests` and `release build`, none of which
    /// mentions Python, and all four happen to borrow a BARE `}` from
    /// `ci.ps1:378`, which is the correct verdict by accident. Both the broken
    /// and the fixed scanner return an empty list here. The delimiter itself is
    /// pinned by [`the_step_scanner_reads_a_one_line_step_by_itself`], on
    /// planted input; how a step is delimited is documented on
    /// [`scan_gate_steps`].
    #[test]
    fn every_gate_step_that_needs_python_says_so() {
        let ci = std::fs::read_to_string(repo_root().join("tools").join("ci.ps1"))
            .expect("tools/ci.ps1 is readable");
        let (steps, naked) = scan_gate_steps(&ci);

        assert!(steps > 30, "only {steps} steps found; the parser is broken");

        let naked: Vec<String> = naked
            .iter()
            .map(|(line, name)| format!("ci.ps1:{line} Step '{name}'"))
            .collect();
        assert!(
            naked.is_empty(),
            "{} gate step(s) run `python` with no precondition, so a machine \
             without it gets FAIL where the file's header promises SKIP:\n  - {}",
            naked.len(),
            naked.join("\n  - ")
        );
    }

    /// The control for [`every_gate_step_that_needs_python_says_so`]: five
    /// planted steps and the verdict the scanner must return for each.
    ///
    /// PROVEN TO FAIL at f0e4a6f: the scanner delimited every step by walking
    /// forward, unconditionally, to the next line starting `}` and reading
    /// `has_precondition` off that line -- so a step written entirely on one
    /// line, which returns to brace depth zero where it began, was read over
    /// the whole of the FOLLOWING step and inherited that step's precondition.
    /// Against `PROBE` below, that delimiter -- which is what the mutation named
    /// next restores; f0e4a6f read `tools/ci.ps1` itself and could not be handed
    /// a fixture at all -- reports `[(1, "guarded one-liner"),
    /// (2, "multi-line, naked")]`: it names the guarded one-liner, which
    /// declares `{ Have python }` right there on its own line, and misses the
    /// naked one at line 5, which borrows the `} { Have python }` of the step
    /// after it.
    ///
    /// TO RE-BREAK IT: in `scan_gate_steps`, replace `let closes_here =
    /// one_line_step_close(line);` with `let closes_here: Option<usize> =
    /// None;`. That leaves [`one_line_step_close`] with no caller, so the
    /// mutated tree also warns `dead_code` -- expected, and not the proof; the
    /// proof is that `assert_eq!` below reports the two verdicts swapped.
    ///
    /// # Why the planted input, and not just the file
    ///
    /// A one-line naked `python` step is the shape most likely to be written
    /// casually -- `Step 'quick py probe' { python tools/probes/x.py }` -- and
    /// it was the one shape the check could not see. Over the 73 `Step`
    /// positions in `tools/ci.ps1` at f0e4a6f, the next `}`-starting line
    /// carries a precondition at 49 of them and is bare at 24, so roughly
    /// two-thirds of the places such a step could be inserted would have
    /// exempted it silently. The step would then FAIL through `Step`'s catch on
    /// `CommandNotFoundException` on every Rust-only machine -- the exact
    /// outcome the sibling test's doc says the precondition mechanism exists to
    /// prevent -- while the test whose job is to catch that stayed green. The
    /// only self-check was `assert!(steps > 30)`, which 73 satisfies whatever
    /// the spans are.
    ///
    /// `ci.ps1`'s own step "every integration suite is run by a gate" plants
    /// probe input to prove its parser can fail. This one did not, so it is the
    /// same fix: hand the scanner steps whose right answers are known.
    ///
    /// # The five steps
    ///
    /// Four of them cross one-line against multi-line and naked against
    /// guarded, so the fix is pinned in both directions: a naked one-liner must
    /// be reported and a guarded one must not, while the two multi-line steps
    /// are the null control whose verdicts must not move. The fifth is the
    /// older comment filter -- untouched by this fix, and asserted here because
    /// planted input is the only place it can be stated as an expectation: a
    /// step that names `python` only inside a `#` comment runs nothing and must
    /// not be reported.
    #[test]
    fn the_step_scanner_reads_a_one_line_step_by_itself() {
        // Deliberately ordered so that BOTH one-liners are misread at f0e4a6f:
        // the guarded one at line 1 borrows the bare `}` at line 4 (and is
        // falsely reported), the naked one at line 5 borrows the
        // `} { Have python }` at line 8 (and is falsely exempted).
        const PROBE: &str = r#"Step 'guarded one-liner' { python tools/probe.py } { Have python }
Step 'multi-line, naked' {
    python tools/probe.py
}
Step 'naked one-liner' { python tools/probe.py }
Step 'multi-line, guarded' {
    python tools/probe.py
} { Have python }
Step 'python only in a comment' {
    # this line says python and runs nothing
    cargo test -p pl-probe
}
"#;

        let (steps, naked) = scan_gate_steps(PROBE);

        assert_eq!(steps, 5, "the planted file has five `Step '` lines");
        assert_eq!(
            naked,
            [(2, "multi-line, naked"), (5, "naked one-liner")],
            "the scanner must report exactly the two steps that run `python` \
             with no precondition of their own, one of each shape; a one-line \
             step is delimited by itself, not by the close of the step after it"
        );
    }

    // -----------------------------------------------------------------------
    // Audit 2026-08-13 round 2, findings 3, 4, 8 and 9
    // -----------------------------------------------------------------------

    /// The body of a top-level `fn`: its signature line down to the `}` in
    /// column zero that closes it.
    ///
    /// Sibling of [`doc_above`], and here for the same reason: two of the
    /// fixes below are about *where* a sentence is allowed to be formed, and a
    /// `SRC.contains(..)` over a six-thousand-line file cannot express that.
    /// Every function in this file is top-level, so the first unindented `}`
    /// after the signature is its own, and nothing here opens a raw string
    /// whose line begins with a brace.
    fn body_of(src: &str, item: &str) -> String {
        let lines: Vec<&str> = src.lines().collect();
        let at = lines
            .iter()
            .position(|l| l.starts_with(item))
            .unwrap_or_else(|| panic!("main.rs no longer declares {item:?}"));
        let end = lines[at..]
            .iter()
            .position(|l| *l == "}")
            .unwrap_or_else(|| panic!("{item:?} has no closing brace in column zero"));
        lines[at..=at + end].join("\n")
    }

    /// A minimal ABIF file, directory first and heap last.
    ///
    /// A transcription of `pl-abif`'s own `build` helper, which lives inside
    /// that crate's `#[cfg(test)] mod tests` and is therefore reachable from
    /// nowhere else; `crates/` takes no external dependencies and there is no
    /// fixture crate to hold a shared copy. Sixty lines of duplication buys a
    /// regression test for a damaged `.ab1` that ships no `.ab1`.
    ///
    /// The LAYOUT IS THE POINT and it is not the common one. Real instruments
    /// usually write the directory after the data, and a tail truncation of
    /// that layout loses the directory and is caught honestly -- "the
    /// directory claims 4 entries ending at byte 484, but the file is 483
    /// bytes". It is this layout, which is also what an interrupted write
    /// produces, where the directory survives and a single entry's payload
    /// falls off the end, so the tag is *dropped* and `Trace::quality` comes
    /// back empty with the file still parsing.
    fn abif(entries: &[(&[u8; 4], i32, i16, &[u8])]) -> Vec<u8> {
        let header_len = 128;
        let dir_off = header_len;
        let mut dir = Vec::new();
        let mut heap = Vec::new();
        let heap_off = dir_off + entries.len() * 28;
        for (name, num, etype, payload) in entries {
            dir.extend_from_slice(*name);
            dir.extend_from_slice(&num.to_be_bytes());
            dir.extend_from_slice(&etype.to_be_bytes());
            dir.extend_from_slice(&1i16.to_be_bytes());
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
            dir.extend_from_slice(&0i32.to_be_bytes());
        }
        let mut out = vec![0u8; header_len];
        out[..4].copy_from_slice(pl_abif::MAGIC);
        out[4..6].copy_from_slice(&101u16.to_be_bytes());
        out[6..10].copy_from_slice(b"tdir");
        out[10..14].copy_from_slice(&1i32.to_be_bytes());
        out[14..16].copy_from_slice(&1023i16.to_be_bytes());
        out[16..18].copy_from_slice(&28i16.to_be_bytes());
        out[18..22].copy_from_slice(&(entries.len() as i32).to_be_bytes());
        out[22..26].copy_from_slice(&((entries.len() * 28) as i32).to_be_bytes());
        out[26..30].copy_from_slice(&(dir_off as i32).to_be_bytes());
        out.extend_from_slice(&dir);
        out.extend_from_slice(&heap);
        out
    }

    /// `pl find` states how many sites a record has, not how many it kept.
    ///
    /// PROVEN TO FAIL at d8c218b: the listing began `let hits = if
    /// m.hits.is_empty() { String::new() }` and then printed `m.hits.len()`,
    /// and the `--json` row printed `m.hits.len()` too. `query::run` caps
    /// *retention* at `MAX_RETAINED_HITS` across the whole result set while
    /// going on counting, so a record whose coordinates were all dropped
    /// printed no hit text at all and reported `"hits": 0`, and one whose
    /// coordinates were partly dropped reported the length of the surviving
    /// vector as its number of sites.
    ///
    /// Measured against the shipped 0.10.1 binary, on a folder holding one
    /// FASTA of 1,000,000 `A` and one of 1,000 `A`, `pl find --motif A`:
    ///
    /// ```text
    /// {"path": "a_big.fa",   ..., "hits": 1000000},
    /// {"path": "b_small.fa", ..., "hits": 0}
    ///   "total_hits": 1001000
    ///
    ///    1000000 bp  undeclared  a_big.fa  1000000 hits at 1+, 2+, 3+, 4+, ...
    ///       1000 bp  undeclared  b_small.fa
    /// 2 records matched, 1001000 hit(s) in total
    /// ```
    ///
    /// A thousand sites reported as none, in both output modes, with the
    /// contradicting footer on the same screen -- and which record loses its
    /// count depends on what else happens to sit in the folder.
    ///
    /// TO RE-BREAK IT: in `find_row`, replace `let hits = if m.hits_total == 0
    /// {` with `let hits = if m.hits.is_empty() {`. That restores exactly the
    /// old first branch, so the all-dropped record goes back to printing
    /// nothing and the first assertion fails.
    ///
    /// Two more one-liners each fail it on their own, and are worth knowing
    /// because they are the other halves of the same fix: replacing
    /// `m.hits_total,` inside the `"  {} hit{} at {}{}"` `format!` with
    /// `m.hits.len() as u64,` fails the partial-prefix assertion, and
    /// replacing `m.hits_total,` in `cmd_find`'s `--json` block with
    /// `m.hits.len(),` fails the source check at the end -- the JSON row is
    /// built inline inside an I/O function and is the one surface here that
    /// cannot be called from a unit test.
    #[test]
    fn a_find_row_counts_the_sites_and_not_the_coordinates_it_kept() {
        let row = pl_index::Row {
            path: "b_small.fa".into(),
            name: "small".into(),
            length: 1_000,
            topology: pl_index::Topology::Undeclared,
            ..Default::default()
        };
        let hit = |start: u64| pl_index::scan::Hit {
            start,
            end: start,
            strand: pl_index::scan::Strand::Forward,
            wrapped: false,
            assumed_circular: false,
        };

        // The budget ran out before this record: counted, nothing kept.
        let all_dropped = pl_index::query::Match {
            row: &row,
            hits: Vec::new(),
            hits_total: 1_000,
        };
        let line = find_row(&all_dropped);
        assert!(
            line.contains("1000 hits"),
            "a record with 1,000 sites was reported as having none: {line:?}"
        );

        // The budget ran out part-way through it: the count is exact, the
        // coordinates are a prefix, and the ellipsis has to follow the count.
        let partial = pl_index::query::Match {
            row: &row,
            hits: vec![hit(12), hit(19)],
            hits_total: 1_000,
        };
        let line = find_row(&partial);
        assert!(
            line.contains("1000 hits at 12+, 19+, ..."),
            "the retained coordinates were printed as the whole story: {line:?}"
        );

        // The control, which is every query anyone runs on purpose: nothing
        // dropped, so nothing is claimed to be missing.
        let whole = pl_index::query::Match {
            row: &row,
            hits: vec![hit(12)],
            hits_total: 1,
        };
        let line = find_row(&whole);
        assert!(line.contains("1 hit at 12+"), "{line:?}");
        assert!(
            !line.contains("..."),
            "nothing was withheld, so nothing may say it was: {line:?}"
        );

        // The other control: a genuinely site-free record still says nothing.
        let none = pl_index::query::Match {
            row: &row,
            hits: Vec::new(),
            hits_total: 0,
        };
        assert!(!find_row(&none).contains("hit"), "{:?}", find_row(&none));

        // `--json` builds its row inline, so this is the only place the same
        // rule can be stated about it.
        let json = body_of(include_str!("main.rs"), "fn cmd_find(");
        assert!(
            !json.contains("m.hits.len()"),
            "cmd_find still prints the retained-hit count somewhere; `hits_total` \
             is the number of sites and `hits.len()` is a memory bound"
        );
    }

    /// Two records of one file are told apart, and named.
    ///
    /// PROVEN TO FAIL at d8c218b: the listing printed length, topology,
    /// `m.row.path` and the hits, and neither `Row::record` nor `Row::name`
    /// reached it -- though both are indexed and both already reach `--json`.
    /// Run against the shipped 0.10.1 binary over this very fixture:
    ///
    /// ```text
    ///         20 bp    circular  multi.gb  10 hits at 1+, 4-, 5+, 8-, ...
    ///         20 bp    circular  multi.gb  4 hits at 2+, 3+, 4-, 5-
    /// ```
    ///
    /// Byte-identical up to the hit list -- and the hit coordinates are
    /// **record-local**, offsets into the packed store from each row's
    /// `seq_off`, so the two lines quote positions measured from different
    /// origins under one indistinguishable label. `--text AmpR`, which matches
    /// against `Row::name`, printed the file twice and never showed the name it
    /// had matched.
    ///
    /// The rest of the tool applies the opposite rule everywhere: `pl
    /// find-motif` prints "2 records in this file; only the first was
    /// searched", `pl info` prints "records 2 in this file; showing the first",
    /// `convert` and `export` refuse multi-record files outright, and the
    /// Library tab already renders `path #N`. `pl find`'s text mode was the one
    /// surface that omitted it while printing record-local coordinates.
    ///
    /// This drives the real thing end to end -- `pl_scan::scan` over the
    /// shipped `tests/library-fixture`, then `pl_index::query::run` -- rather
    /// than hand-building rows, because the claim being pinned is that the
    /// index really does hand `pl find` two distinguishable records for that
    /// file and `pl find` really does distinguish them.
    ///
    /// TO RE-BREAK IT: in `find_row`, replace `format!(" #{}", m.row.record +
    /// 1)` with `String::new()`. The `#2` assertion then fails. Replacing
    /// `format!("  {}", m.row.name)` with `String::new()` fails the two name
    /// assertions the same way; both together restore d8c218b's line exactly.
    #[test]
    fn the_two_records_of_one_file_are_told_apart_in_the_listing() {
        let fixture = repo_root().join("tests").join("library-fixture");
        let (lib, _) = pl_scan::scan(&fixture, 0, &pl_scan::ScanOptions::default());
        let motif = pl_index::scan::Motif::new("A").expect("A is an IUPAC code");
        let q = pl_index::query::Query {
            motif: Some(motif),
            ..Default::default()
        };
        let results = pl_index::query::run(&lib.rows, &lib.packed, &q);

        let mut rows: Vec<String> = Vec::new();
        for m in &results.matches {
            if m.row.path == "multi.gb" {
                rows.push(find_row(m));
            }
        }
        assert_eq!(
            rows.len(),
            2,
            "multi.gb holds two records and both contain an A: {rows:?}"
        );
        assert_ne!(
            rows[0], rows[1],
            "two records carrying record-local coordinates printed the same label"
        );
        assert!(
            rows.iter().any(|r| r.contains("multi.gb  m1")),
            "the first record is unsuffixed and named: {rows:?}"
        );
        assert!(
            rows.iter().any(|r| r.contains("multi.gb #2  m2")),
            "the second record is suffixed 1-based and named: {rows:?}"
        );
        assert_eq!(
            rows.iter().filter(|r| r.contains('#')).count(),
            1,
            "only the records after the first take a suffix: {rows:?}"
        );
    }

    /// `pl index --verify` does not report a pass it never measured.
    ///
    /// PROVEN TO FAIL at d8c218b: the verdict was printed on `wrong.is_empty()`
    /// alone, and `wrong` is empty both when every comparison agreed and when
    /// there were no comparisons. The loop skips every row whose `content` is
    /// empty -- which is exactly the class `pl-scan`'s size gate deliberately
    /// never hashes, plus cloud placeholders that were never downloaded -- and
    /// those rows were never counted or named. Against the shipped 0.10.1
    /// binary, on a folder holding one 64,000,061-byte FASTA and nothing else:
    ///
    /// ```text
    /// $ pl index <dir> --index-at <idx> --verify
    /// 0 file(s) re-read
    /// every stored hash still matches the bytes on disk        (exit 0)
    /// ```
    ///
    /// A clean bill of health for a non-empty library, from zero comparisons.
    /// The mechanism is not globally inert -- editing an indexed `.gb` and
    /// re-verifying does correctly report "1 file(s) changed without the index
    /// noticing" -- so the silence was specific to the skipped rows, which is
    /// what made it credible. USAGE's "re-read every file and check its stored
    /// hash" is corrected in the same change.
    ///
    /// TO RE-BREAK IT: in `verify_verdict`, replace `} else if
    /// checked.is_empty() {` with `} else if false {`. The zero-comparison case
    /// falls through to the reassurance again and the first assertion fails.
    #[test]
    fn verify_does_not_report_a_pass_it_never_measured() {
        let none = verify_verdict(&[], &["huge.fa"], &[], "root");
        assert!(
            !none.contains("every stored hash still matches"),
            "a pass asserted from zero comparisons:\n{none}"
        );
        assert!(
            none.contains("nothing in this index carries a hash to check"),
            "{none}"
        );
        assert!(
            none.contains("huge.fa"),
            "the unchecked rows have to be nameable, not just countable:\n{none}"
        );
        assert!(none.starts_with("0 file(s) re-read\n"), "{none}");

        // Control one: a comparison that happened and agreed still earns the
        // reassurance, and says nothing about skipping when nothing was
        // skipped. The fix must not make `--verify` unable to pass.
        let pass = verify_verdict(&["a.gb"], &[], &[], "root");
        assert!(
            pass.contains("every stored hash still matches the bytes on disk"),
            "{pass}"
        );
        assert!(!pass.contains("carry no stored hash"), "{pass}");
        assert!(!pass.contains("nothing in this index"), "{pass}");

        // Control two: a disagreement still outranks both, still names the
        // file, and still says how to fix it -- while the skipped row is
        // reported alongside rather than instead.
        let bad = verify_verdict(&["a.gb"], &["huge.fa"], &["a.gb".to_string()], "root");
        assert!(
            bad.contains("1 file(s) changed without the index noticing"),
            "{bad}"
        );
        assert!(bad.contains("run 'pl index root --rebuild'"), "{bad}");
        assert!(!bad.contains("every stored hash still matches"), "{bad}");
        assert!(bad.contains("huge.fa"), "{bad}");
    }

    /// A damaged `.ab1` is not described as carrying no quality values.
    ///
    /// PROVEN TO FAIL at d8c218b: `pl trace` printed "no quality in this file"
    /// and `pl sanger` printed "no quality values in this file" whenever
    /// `Trace::quality` was empty, from the emptiness alone.
    /// `pl_abif::Trace::quality_was_dropped` exists to separate the two reasons
    /// it can be empty, and `crates/pl-abif/src/lib.rs` says why in as many
    /// words: "announcing 'no quality values in this file' about a file that
    /// has them is simply false." Exactly one non-test caller obeyed it, the
    /// GUI's reads panel.
    ///
    /// Measured against the shipped 0.10.1 binary on a fixture built exactly
    /// as below and truncated by one byte:
    ///
    /// ```text
    /// $ pl trace read_trunc.ab1
    ///         60 bases      0 ambiguous   no quality in this file
    /// $ pl sanger read_trunc.ab1 --ref ref.fa
    ///   no quality values in this file
    ///         30  ref C -> read A   Q?  no quality
    /// ```
    ///
    /// -- byte-identical to what a file whose `PCON2` is genuinely absent
    /// prints. The two lead somewhere different: "the facility sent no quality
    /// scores" is ordinary and nothing to act on, while "this file is damaged"
    /// is the remedy the software already knew and was hiding. Nothing
    /// downstream produces a wrong base, because every difference then comes
    /// back at `Confidence::Unknown`, which counts against being clean -- the
    /// cost is a user who re-downloads nothing.
    ///
    /// TO RE-BREAK IT: in `quality_absence`, replace `if dropped {` with `if
    /// false {`. The damaged fixture is then described with the plain sentence
    /// again and the `!said.contains("no quality")` assertion fails.
    #[test]
    fn a_damaged_ab1_is_not_described_as_carrying_no_quality() {
        // PCON2 is written last, so its payload is the last thing in the file
        // and one byte off the tail loses exactly it.
        let whole = abif(&[
            (b"PBAS", 2, 2, b"ACGTACGTAC"),
            (b"PCON", 2, 2, &[20, 30, 40, 50, 60, 60, 60, 60, 60, 60]),
        ]);
        let intact = pl_abif::parse(&whole).expect("the fixture parses");
        assert!(
            !intact.quality.is_empty(),
            "the fixture has to carry quality for losing it to mean anything"
        );

        let mut damaged = whole.clone();
        damaged.truncate(whole.len() - 1);
        let t = pl_abif::parse(&damaged).expect("the read itself is still intact");
        assert!(t.quality.is_empty(), "the payload really is gone");
        assert!(t.quality_was_dropped(), "and PCON2 is why");

        let said = quality_absence(t.quality_was_dropped());
        assert!(
            !said.contains("no quality"),
            "a file that carries quality values was said to carry none: {said:?}"
        );
        assert!(said.contains("could not be read"), "{said:?}");

        // The control: a file that genuinely has no PCON2 keeps the plain
        // sentence, which is the true one about it.
        let bare = abif(&[(b"PBAS", 2, 2, b"ACGTACGTAC")]);
        let t = pl_abif::parse(&bare).expect("a file with no PCON2 parses");
        assert!(t.quality.is_empty());
        assert!(!t.quality_was_dropped());
        assert_eq!(
            quality_absence(t.quality_was_dropped()),
            "no quality values in this file"
        );

        // The per-difference note takes the same fork, because a column of
        // `Q?  no quality` would carry the wrong conclusion away even after
        // the header line told the truth.
        assert!(
            !confidence_note(pl_sanger::Confidence::Unknown, true).contains("no quality"),
            "{:?}",
            confidence_note(pl_sanger::Confidence::Unknown, true)
        );
        assert_eq!(
            confidence_note(pl_sanger::Confidence::Unknown, false),
            "  no quality"
        );
        assert_eq!(
            confidence_note(pl_sanger::Confidence::Low, true),
            "  low confidence"
        );
        assert_eq!(confidence_note(pl_sanger::Confidence::High, false), "");
    }

    /// Neither CLI read verb forms the sentence itself.
    ///
    /// The companion to
    /// [`a_damaged_ab1_is_not_described_as_carrying_no_quality`], and it exists
    /// because that one cannot see the plumbing. `pl sanger` parses each
    /// `.ab1`, copies three things out of the `Trace` and drops it -- so at
    /// d8c218b `quality_was_dropped` was not even in scope at the line that
    /// needed it, and a fix that only corrected the wording of a helper while
    /// leaving the call site passing a constant would look identical from
    /// outside. There is no way to run the binary from a unit test in this
    /// crate (`CARGO_BIN_EXE_pl` exists only for integration targets), so the
    /// call sites are pinned by reading them.
    ///
    /// PROVEN TO FAIL at d8c218b: `cmd_sanger` contained `None if
    /// qual.is_empty() => println!("  no quality values in this file")` and
    /// `pl_sanger::Confidence::Unknown => "  no quality".into()`, and
    /// `cmd_trace` contained `None => "no quality in this file".into()` -- three
    /// occurrences of the forbidden text inside the two bodies, where this test
    /// permits none.
    ///
    /// TO RE-BREAK IT: in `cmd_sanger`, replace `None if rd.qual.is_empty() =>
    /// println!("  {}", quality_absence(rd.quality_dropped)),` with `None if
    /// rd.qual.is_empty() => println!("  no quality values in this file"),`.
    /// The first assertion then fails on `fn cmd_sanger(`.
    #[test]
    fn neither_cli_read_verb_forms_the_no_quality_sentence_itself() {
        const SRC: &str = include_str!("main.rs");

        for verb in ["fn cmd_sanger(", "fn cmd_trace("] {
            let body = body_of(SRC, verb);
            assert!(
                !body.contains("no quality"),
                "{verb} spells the sentence out; only `quality_absence` and \
                 `confidence_note` may know which of the two things an empty \
                 `Trace::quality` means"
            );
        }

        // ...and each of them asks with the file's own answer, not a constant.
        let sanger = body_of(SRC, "fn cmd_sanger(");
        assert!(
            sanger.contains("quality_absence(rd.quality_dropped)"),
            "pl sanger stopped passing the flag it keeps a `SangerRead` for"
        );
        assert!(
            sanger.contains("confidence_note(d.confidence, rd.quality_dropped)"),
            "the per-difference note stopped taking the flag"
        );
        let trace = body_of(SRC, "fn cmd_trace(");
        assert!(
            trace.contains("quality_absence(t.quality_was_dropped())"),
            "pl trace stopped asking the trace"
        );
    }

    /// `pl licences` prints, for the faces this binary links, the digests
    /// NOTICE records -- and computes them, so the join is the bytes.
    ///
    /// NOTICE carried this as "STILL OWED" from 2026-08-04 to 2026-09-03: the
    /// executable embedded 825,168 bytes of Liberation Sans under OFL 1.1 and
    /// its licence view said nothing about fonts. `include_str!` of NOTICE
    /// rather than a digest literal, for the reason `pl-draw`'s
    /// `the_vendored_faces_are_the_files_notice_records` gives: a hash in two
    /// places with nothing joining them could fail if a face were swapped and
    /// could not fail if the record were mistyped.
    #[test]
    fn the_font_block_records_the_faces_this_binary_links() {
        const NOTICE: &str = include_str!("../../../NOTICE");
        let block = font_notice();
        for (what, bytes) in [
            ("Liberation Sans", pl_draw::font::REGULAR),
            ("Liberation Sans Bold", pl_draw::font::BOLD),
        ] {
            let digest = pl_core::sha256::sha256_hex(bytes);
            assert!(
                block.contains(&digest),
                "{what}: `pl licences` does not print {digest}"
            );
            assert!(
                NOTICE.contains(&digest),
                "{what}: NOTICE does not record {digest}, which is what this binary links"
            );
            let len = pl_draw::commas(bytes.len() as u64);
            assert!(
                block.contains(&len),
                "{what}: the block does not print {len} bytes"
            );
        }
        // OFL clause 2: the copyright notice and the licence, in each copy.
        for owed in [
            "Google Corporation",
            "Red Hat, Inc.",
            "Reserved Font Name",
            "SIL OPEN FONT LICENSE Version 1.1",
        ] {
            assert!(block.contains(owed), "the block does not carry {owed:?}");
        }
        assert!(
            block.contains(pl_draw::font::OFL),
            "the licence text is not printed whole"
        );
        // And no face this binary does not carry: the app's are its own
        // page's business, and naming them here would be NOTICE's "seven
        // faces" miscount in the other direction.
        for not_here in ["Plex", "Inter", "Phosphor", "Hack", "Ubuntu", "Noto"] {
            assert!(
                !block.contains(not_here),
                "the block names {not_here}, which pl does not link"
            );
        }
    }
}
