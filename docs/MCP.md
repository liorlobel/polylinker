# Connecting an assistant

`bins/pl-mcp` is an MCP server: seventeen read-only tools over JSON-RPC on stdin and
stdout, so an assistant can ask questions about a plasmid on your disk. It has
no dependencies, like the crates behind it, and **no tool in it writes
anything** — `no_tool_can_write_anything` in `bins/pl-mcp/src/main.rs` holds it
to that by reading the tool names, because an assistant driving a tool server is
exactly where an accidental overwrite is unrecoverable and there is no undo
across a process boundary.

## Where it can connect

| Client | Works | Why |
|---|---|---|
| Claude Desktop (Windows, macOS) | yes | launches local servers over stdio |
| Claude Code | yes | same |
| claude.ai in a browser, or the mobile apps | no | those take a server at a URL; this one speaks stdio and must share a machine with the client |

Reaching the browser and the phone would mean putting an HTTP front end on it.
That is a real piece of work and none of it is written: there is no HTTP code in
this repository, and adding it would give the server its first dependency and its
first listening socket.

## Where the binary already is

Every release carries it beside `pl` and `polylinker`. `tools/check-msi.ps1`
asserts `pl-mcp.exe` is in the MSI and `tools/check-archive.ps1` asserts it is in
the archive, on every push, so these are not paths to hope for:

| How you installed | Path |
|---|---|
| Windows `.msi`, "for everyone" | `C:\Program Files\Polylinker\pl-mcp.exe` |
| Windows `.msi`, "for me" (the default) | `%LOCALAPPDATA%\Apps\Polylinker\pl-mcp.exe` |
| Windows `.zip` | `pl-mcp.exe`, beside `polylinker.exe` where you unpacked it |
| macOS `.dmg` | `/Applications/Polylinker.app/Contents/MacOS/pl-mcp` |
| macOS or Linux `.tar.gz` | `pl-mcp`, beside the others |
| From source | `target/release/pl-mcp`, after `cargo build --release -p pl-mcp` |

`%LOCALAPPDATA%\Apps\`, not `Programs\`. That path was read off a real per-user
install; `tools/installer/Polylinker.wxs` records why, having had the wrong name
in it until 2026-08-16.

## Configuring it

Claude Desktop reads `%APPDATA%\Claude\claude_desktop_config.json` on Windows and
`~/Library/Application Support/Claude/claude_desktop_config.json` on macOS. Add
one entry and restart the app:

```json
{
  "mcpServers": {
    "polylinker": {
      "command": "C:\\Program Files\\Polylinker\\pl-mcp.exe"
    }
  }
}
```

Claude Code takes it as one line:

```sh
claude mcp add polylinker -- /Applications/Polylinker.app/Contents/MacOS/pl-mcp
```

The server takes no arguments, reads no configuration file and opens no socket.
It reads the files whose paths it is given and nothing else.

## What it can be asked

| Tool | What it answers |
|---|---|
| `read_molecule` | Length, topology, GC, how many features, what format the file was. |
| `annotate` | Which known features are in it — as proposals to check against a cited accession, and only rows a named curator signed off unless `include_proposed` is set. |
| `digest` | Where named enzymes cut and what fragments come out, both strands, across the origin of a circular molecule. |
| `find_motif` | Where a sequence occurs, on both strands, IUPAC degenerate codes allowed — so it answers for any site you can write down, where `digest` knows only the enzymes it ships. A site spanning the origin of a circular molecule is found, not missed. |
| `search_library` | The same question over a whole FOLDER: which records in it carry this motif or this enzyme's site, or carry this name or annotation text, or fall in this length or feature-count range — and with `absent`, which ones do **not** carry the site, so a backbone still free of the enzyme you mean to cut with can be found. A record it could not search is reported as excluded, never counted as a non-match. |
| `simulate_gel` | Will the digest be readable? Where each band lands against a ladder, and **which fragments share a band** — two fragments a few hundred bp apart at 6 kb are one band in the tube and two rows in a table. Modelled, not measured, and it says so. |
| `open_reading_frames` | ORFs in six frames, under any of the 27 NCBI genetic codes. |
| `sequence_statistics` | Base composition, GC, codon usage with RSCU, repeats that make a construct hard to synthesise — and for a residue chain, mass, pI, extinction at 280 nm, GRAVY and the instability index. Every figure carries what it was computed from. |
| `compare_molecules` | What changed between two files, as whole events rather than one row per base, and what each change does to the protein. Rotation is reported as a different origin, not as every base changed. |
| `verify_clone` | Aligns Sanger reads (`.ab1`, or bases given directly) to a reference and says whether the clone is right: strand, coverage, identity, every difference with its Phred score, and what each does to the protein. A read that could not be placed is reported as placing nothing, not as a difference. |
| `plan_mutation` | The inverse: given the protein change you want, which DNA change makes it — every codon the code allows, what each costs in bases, how often the molecule's own CDSs use it, and a silent companion edit that makes a unique restriction site so clones can be screened by digest. |
| `melting_temperature` | Nearest-neighbour Tm for one oligo or a list of them. |
| `design_primers` | Picks a PCR primer pair for a region: footprint Tm, amplicon length, an annealing temperature per polymerase, and an off-target scan of the template. A refusal carries the attrition tally rather than an empty list. |
| `primer_sites` | Where a primer you already have anneals: strand, span, the annealed footprint, any 5' tail, mismatches, and Tm over the footprint only. More than one site is called out as such. |
| `read_trace` | What an `.ab1` says on its own — bases, ambiguous calls, mean Phred, sample name — and whether a human edited it, in which case the machine's call is what comes back. |
| `checksum` | SEGUID v2. `cdseguid` for a circular molecule, the same however it was rotated and whichever strand came first. |
| `methods` | The methods paragraph for an operation, with its limits, generated from the parameters the code actually uses. Twelve topics: `tm`, `digest`, `gel`, `orfs`, `sanger`, `annotate`, `checksum`, `goldengate`, `cloning`, `primers`, `design`, `map`. |

## What it is for

The point is not that an assistant can run `digest`. It is that the questions a
cloning project actually generates are questions you would otherwise answer by
opening a file in a viewer, reading numbers off it, and typing them somewhere
else — and that an assistant with these seventeen tools can answer several of them in
one pass without any of those numbers being retyped or remembered.

**Did my clone come back right?** Two tools answer this from different inputs.
`verify_clone` takes the sequencing reads themselves -- the `.ab1` files the
facility returned -- aligns each to the design file and reports what differs,
with the basecaller's own confidence attached to every base and the protein
consequence of each difference. `compare_molecules` takes an assembled
sequence instead, once you have one, and is the one worth connecting this for. It reports events, not a wall of per-base
rows; it names the gene a change falls in and what the change does to the
protein; and because a circular molecule has no first base, it reports a
sequencing read that starts somewhere else as the same sequence from a different
origin instead of as a total mismatch. Ask it against a whole folder of returns
and the assistant can tell you which ones to re-pick.

**Which edit do I actually order?** `plan_mutation` takes the protein change you
want and hands back the codons that produce it, what each costs in bases, and
which of them the construct's own genes already use — no host table is assumed,
the preference is measured from the plasmid in front of you and the number of
codons it was measured over is reported. The silent companion it looks for is the
part that saves a week: a synonymous change nearby that creates or destroys a
site unique in the whole plasmid, checked to be synonymous in *every* gene
covering those bases, so you screen transformants with a digest instead of paying
for sequencing.

**Is this construct going to be a problem?** `sequence_statistics` reports the
repeats that make a sequence hard to synthesise or unstable to keep, before a
vendor quotes on it.

**Which enzyme tells these two apart?** `digest` over a few candidates, and the
assistant picks one that cuts the right one once and the wrong one never.

**Are these the same plasmid?** `checksum` over a freezer's worth of files.
`cdseguid` is rotation-invariant, so two exports of one plasmid that start at
different bases get the same answer — which is the comparison a filename cannot
make and a byte comparison gets wrong.

**Which of my plasmids can I cut with this?** `search_library` over the folder
they live in, with `absent` set: the answer is the records that carry no site for
the enzyme, which is the shape of the question a cloning step actually asks. The
same call with `absent` off answers the other half — every construct that already
carries the site, so a guide RNA target or a screening band can be checked for
uniqueness across the library rather than one file at a time. It is also the only
tool here that reads a folder; everything else takes a single path.

**What do I write in the paper?** `methods` returns the methods paragraph for an
operation with its limits, generated from the parameters the code uses, so the
sentence describes the computation that actually ran.

## What it cannot do

- **It cannot change a file.** There is no write, save, convert, edit, delete or
  export tool, and a test enforces the absence by name. An assistant can plan an
  edit and tell you exactly what to apply; you apply it in the app or the CLI.
- **It reads local paths only.** No URL fetching, no network.
- **`annotate` proposes.** The database is 89 curator-signed records against
  SnapGene's 1,367, with no promoter, no terminator and no origin among them.
  The tool says what it has no rows for, so an absence is not read as an answer.
- **No CAI**, deliberately: it is defined against a reference set of highly
  expressed genes from one organism, and no such set ships here.
- **`design_primers` scans the template, not a genome.** Its off-target check
  covers the molecule you gave it and says so on every run; it is not a
  substitute for a search against the host. Its Tm window is also on the
  model's 50 mM Na+ scale, about 5 C below an ordinary PCR buffer, so the
  numbers compare to each other rather than to a thermocycler.
- **`simulate_gel` models mobility, it does not measure it.** Migration is
  taken as linear in log10(length) across the published resolving range: good
  enough to say whether two fragments will separate, not good enough to size an
  unknown band, and every answer carries that sentence. Supercoiling is not
  modelled either, which is why an uncut circular plasmid comes back with no
  band at all rather than one at its contour length.
- **`search_library` writes no index.** `pl index` saves one and this will read
  it, so a library that has been indexed is searched from the index and only the
  changed files are re-read. Without one every call reads every file again: the
  tool cannot write the index that would make the second call fast, because the
  promise above is that it cannot write anything. Its walk also stops at 32
  directory levels by default, does not follow symlinks, and skips `.git`,
  `node_modules`, `target` and `.polylinker`; a walk that hit the depth bound
  says so in the reply, where the CLI says it on stderr.
- **The protocol revision is `2024-11-05`**, the first one published, pinned at
  `bins/pl-mcp/src/main.rs`. Clients negotiate and current ones accept it. It
  has not been tested against a client that refuses it, and that constant is the
  single place to change if one ever does.

## Checking it works

The server is a program that reads lines, so you can drive it by hand. Three
lines in, two replies out:

```sh
printf '%s\n' \
  '{"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2024-11-05","capabilities":{},"clientInfo":{"name":"probe","version":"0"}}}' \
  '{"jsonrpc":"2.0","method":"notifications/initialized"}' \
  '{"jsonrpc":"2.0","id":2,"method":"tools/list"}' | pl-mcp
```

On the 0.20.0 build the first reply is
`{"capabilities":{"tools":{}},"protocolVersion":"2024-11-05","serverInfo":{"name":"polylinker","version":"0.20.0"}}`
and the second lists seventeen tools. Nothing is written to stderr and the exit status
is 0. If your client shows the server as failed, run those three lines first: a
reply here and a failure there is a client configuration problem, not a server
one.
