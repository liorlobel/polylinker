# Polylinker

**A free, open, offline plasmid editor with annotations you can audit.**

Reads your lab's real files, including SnapGene `.dna`. Annotates from an openly
licensed database that cites every source. Publishes its own correctness. Never
sends a sequence anywhere.

> **Status: pre-release.** The desktop app, the `pl` command line, the browser
> build, Python bindings and an MCP server all work today, across 23 workspace
> crates and 194,873 lines of Rust, 112,883 of it dependency-free (159 `.rs`
> files under `crates/` and `bins/`), with 2,336 `#[test]` functions and a
> 78-step gate (`Step` invocations in `tools/ci.ps1`) that cross-checks the
> answers against Biopython, pydna, SciPy and the SEGUID reference
> implementation. Counted 2026-08-10, and recounted on every test run since:
> tests are lines matching `^\s*#\[test\]`, the attribute at the start of a
> line, so a `#[test]` written mid-sentence in a doc comment is prose rather
> than a test; lines are `wc -l`; crates are the `members` of the root
> `Cargo.toml`; **dependency-free** is a property of a crate and not a mood —
> a member every one of whose dependencies is another member of this
> workspace. Twenty-one of the twenty-three are, and the two that are not are
> the two that face outwards: `bins/pl-gui` (eframe, rfd, egui-phosphor, and on macOS only the objc2 trio for its menu bar and Dock icon) and
> `crates/pl-py` (pyo3). All six numbers are recomputed from the tree by
> `the_readme_headline_counts_are_the_counts_in_the_tree` in
> `bins/pl/src/main.rs`, which fails the gate when this paragraph disagrees
> with it. They are asserted rather than written down because writing them
> down did not work: the original figures here — 16 crates, ~47,500 lines,
> 812 tests, 39 steps — were two to three times stale; the hand recount that
> replaced them on 2026-08-04 — 125,788 lines, 119 files, 1,593 tests,
> 43 steps — went stale the same day it landed; and the recount after *that*
> was pinned by the test above while still calling every one of those lines
> dependency-free, counting `pl-gui`'s and `pl-py`'s as though they took
> nothing. A number a test recomputes is not the same thing as a sentence a
> test reads, which is why the adjective now has a marker of its own.
>
> **One thing here is a settled decision rather than an unfinished one**, and it
> is the one that decides whether you should trust the download: the builds are
> **unsigned**. There is no code-signing certificate and none is planned, so
> Windows and macOS do not recognise the publisher and say so — SmartScreen's
> *"Windows protected your PC"* on first run, a flat Gatekeeper refusal on
> macOS, and on a managed machine a policy that may refuse to run them at all.
> The release *manifest* is a separate question and is
> signed: `SHA256SUMS.txt` carries an Ed25519 signature made by a key whose
> public half is compiled into `pl` and the editor, which is what `pl update`
> checks before it keeps a byte. An operating system has never heard of that key, so
> it buys you nothing at the SmartScreen dialog and everything afterwards. The
> features database used to be the second entry on this list and is not any
> more — the 89 records `pl annotate` searches by default each carry a
> named curator in `features/SIGNOFF.tsv`, and an approval lapses by itself the
> moment the row it approves changes. The table also holds 24 rows a program
> added and nobody has read; those are `proposed`, they are not searched, and
> `--include-proposed` is how to see them. See
> [Where this actually is](#where-this-actually-is).
>
> **The newest thing on this page is also the least proven, and it is a
> download rather than a feature: `windows-arm64`.** There is now a fourth pair
> of Windows files — a zip and an MSI — for Windows on ARM64, and they are
> produced and exercised by a `windows-11-arm` GitHub runner and by nothing
> else, because no other machine here can make one. The
> `aarch64-pc-windows-msvc` target is installed and compiles this workspace's
> library crates; every *executable* then dies at
> `linker 'link.exe' not found`, because the ARM64 MSVC toolset is not on the
> only workstation this project has — measured rather than assumed: that
> machine's MSVC install offers `x64` and `x86` target linkers under
> `Hostx64\` and no `arm64` one. So **no person has ever run a Polylinker
> binary on Windows ARM64** — not the editor's window, not `pl`, not the
> installer — and every timing, every corpus figure and every "verified
> natively" claim below is an x86-64 claim, because there was nowhere else to
> measure one. **The gate this paragraph counts the steps of does not run on
> that platform at all**: it has three legs and none of them is ARM64. What
> ARM64 gets on every commit is `fmt`, `clippy` and the Rust test suite,
> natively, and the archive and the installer as well — packed, verified,
> installed and uninstalled on every push and pull request, which is more than
> this paragraph claimed until 2026-08-15. **The one thing it was held to and
> failed, it now passes.** Every ARM64 binary in v0.11.0 imported
> `VCRUNTIME140.dll`, a DLL that is not part of Windows and whose
> redistributable needs the administrator rights this project's whole premise
> says the user does not have; `.cargo/config.toml` scoped `+crt-static` to the
> x86-64 triple and named no ARM64 one. v0.11.1 declares it for both, and two
> checks now stand behind that rather than one sentence: the byte scan that
> asserts the absence of those imports runs on the ARM64 leg, on the staged
> payload, on every push — it did not run there before, which is why the gap
> lasted the fifteen hours it did (this said "four days" until 2026-09-04;
> 546a288 built the first Windows ARM64 binary at 2026-08-15 00:33:44 +0300 and
> b092ee4 added the flag at 15:27:49) — and a gate step refuses any release
> platform whose triple
> has no `+crt-static` declared, so platform five fails before it builds rather
> than after it ships. What ARM64 still does not get is stated in full in the
> row of the table below and in
> [`docs/RELEASING.md`](docs/RELEASING.md#windows-on-arm64), because a fourth
> download that quietly means less than the other three is exactly the shape of
> claim this project keeps finding in its own prose.

---

## Why

A third-year graduate student on a locked-down university PC cannot edit a
sequence, run an alignment, simulate a digest, or customise an enzyme set —
because those are all behind SnapGene's paid tier, and they have no budget line.
Meanwhile every open annotation tool in the field depends on a features database
that was scraped from a proprietary product and redistributed without a licence.

Polylinker exists to fix the second problem, and the first one follows.

## What is actually different

Not "SnapGene but free" — that has been tried at least five times and lost every
time. Three things nobody has built:

1. **An openly licensed, provenance-tracked features database.** Every
   annotation records its source database, accession, licence, percent identity
   and the database version that produced it. No magic, no scraped prose.
2. **A public correctness benchmark.** A CC0 truth set of
   `(input, operation, expected checksum)` triples using rotation- and
   strand-invariant `cdseguid` checksums, so two tools can be compared on
   *the molecule they produced* rather than on byte-identical output. Any tool
   can run it, including the commercial ones.
3. **A publication-quality map renderer** — a ring for a plasmid, a horizontal
   track for a PCR product, a linearised vector or a gBlock — published
   standalone under a permissive licence so seqviz, plascad, OpenCloning and
   pLannotate can all use it.

Each ships before the app, stands alone, and survives the app.

## Where this actually is

| Component | State |
|---|---|
| [`crates/`](crates) + [`bins/pl`](bins/pl) | **The Rust core and CLI.** `pl-core` (model, SEGUID checksums, sequence search), `pl-enzymes` (digestion, Type IIP and Type IIS), `pl-clone` (sticky ends, fragments, PCR, Gibson and Golden Gate), `pl-fileio` (`.dna`, GenBank, FASTA), `pl-draw` (maps as SVG, PDF, EPS and PNG — a ring for a circular molecule, a horizontal track for a linear one, from one description that all four writers consume), `pl-thermo` (melting temperature), `pl-primer` (binding sites), `pl-design` (choosing a primer pair, **no I/O**), `pl-abif` (Sanger traces), `pl-index` (the library: packed sequence store and queries, **no I/O**), `pl-scan` (the library index on disk: one of the two crates that touch the filesystem, `pl-update` being the other), `pl-features` (the features database and the annotator over it: k-mer seeding, infix alignment, six-frame protein matching, and the sign-off gate that decides which rows a release may search), `pl-update` (the compiled-in Ed25519 key that signed release manifests are checked against, and an updater that verifies a signature before it keeps a byte — reached from `pl update`, a verb you type, and from the editor's off-by-default check, which asks and never downloads; from nowhere else, and two tests read the sources to keep it that way; see [`docs/RELEASING.md`](docs/RELEASING.md)), `pl-wasm` (browser ABI), and the `pl` command. **Zero external dependencies.** |
| [`bins/pl-gui`](bins/pl-gui) | **The desktop app**, `polylinker.exe`. egui; one static binary, no webview. **File ▸ New (Ctrl+N) makes a molecule out of bases you paste in** — a gBlock from an email, a vendor's plain sequence, 300 bp out of a message — taking line breaks, a FASTA header, the numbers off a sequence listing, lower case and U; it says what it ignored, refuses anything that is not a nucleotide by naming the character and its position, and asks for circular or linear at creation because that answer changes every answer after it. Opening or pasting a molecule searches it against the 89-record features database compiled into the binary and lists what it found at the top of the Features tab **as proposals** — each with its identity *and* its coverage, whether the match was nucleotide or protein, the record's `PLF:` id, and whether a curator has ever checked that record. **Nothing reaches your document until you press Accept**, one proposal or all of them; each accepted feature is one undo step and carries the same provenance note `pl annotate --genbank` writes, from the same function. The panel says what the database has no rows for, so an absence is not read as an answer. Turn the search off with "Annotate on open"; it never asks the network either way. **Paste an oligo into the Primers tab and it shows you every place that oligo anneals** — both strands, the annealed footprint kept apart from any 5' tail, a melting temperature over the footprint alone, each site drawn on the map and boxed in the sequence view, and the site *count* stated before the list, because a primer that binds twice is a failed PCR. It is the same `pl-primer` engine `pl primers` calls, with the same defaults and the same seed bounds, and a test compares the two answers rather than trusting them to match. **The amino-acid track is something you can take away**: Copy protein (Ctrl+Shift+P) puts the selection's reading on the clipboard, the Features toolbar copies the selected feature's, and Save ▸ Protein FASTA… writes every reading in the document. Each record carries `transl_table=` and a GenBank location in its header, because Polylinker offers all 27 NCBI tables with a per-feature override and thirteen of them do not treat `TGA` as a stop — a residue string alone does not determine its own bases. A ragged length, a reverse strand, a `join()`, an internal stop and a CDS running off the end of a linear molecule are each said in the header rather than left to be noticed. Contacts nothing unless you switch on the update check under Help, which ships off and never downloads. |
| [`bench/`](bench/README.md) | **`polylinker-bench` v0.1** — a CC0 truth set, 176 cases, every expected value from an independent oracle. Polylinker scores **176/176, zero failures, nothing declined**. |
| `prototype/dna-reader.html` | **Usable today.** The same Rust core compiled to wasm32 and inlined into one HTML file: opens `.dna`, GenBank and FASTA, draws maps, digests, exports GenBank/FASTA/SVG. **Its map is its own — neither `pl-draw` nor the TypeScript package.** The page carries a ~230-line renderer of its own, `renderMap` branching to `renderCircular` and `renderLinear`, and it has drawn a linear molecule as a horizontal track since 2026-07-26 (`d20056b`): driven in jsdom on a 420 bp linear record it emits **no `<circle>` at all** and one horizontal axis, `x1=56 x2=620 y1=y2=96`, captioned `linfrag.gb · 420 bp linear`. The same fixture made circular gives two `<circle>`s and arced feature paths instead, so both branches work. **Until 2026-08-14 this cell said the opposite** — that the map was "the TypeScript renderer in `packages/circular-map`, not `pl-draw`", and that it therefore "still draws a linear molecule as a ring with a gap in it". Both halves were false on the day they were written, 2026-08-07 (`14250f2`), twelve days after `renderLinear` landed, and this page has never loaded anything out of `packages/` at all — no `<script src>`, no `import`, no fetch. Understating the capability was the smaller half of that error. The larger half is what the sentence hid: **four things in this repository draw a plasmid map, and what checks them against each other is thinner than four renderers deserve.** They are [`crates/pl-draw`](crates/pl-draw) (Rust; every exported figure, ring and track, from `pl export` and from the app's Save), [`bins/pl-gui/src/map.rs`](bins/pl-gui/src/map.rs) (the desktop app's on-screen map, painted straight to egui, sharing `pl_draw::ring`'s circular layout), [`packages/circular-map`](packages/circular-map) (TypeScript, standalone, **circular only** — *that* is the renderer that still draws a linear molecule as a gapped ring, `LINEAR_GAP` at `src/render.ts:83`) and this page's own. Of the six pairs, two are checked and four are not: `crates/pl-draw/tests/agreement.rs` replays a fixture generated from the TypeScript, and the gate regenerates that fixture rather than merely reading it, but the check is helper-level — it never builds a molecule and never compares an arc, a radius or a label column, which [`crates/pl-draw/src/lib.rs`](crates/pl-draw/src/lib.rs) says of itself; and the app's on-screen map is held to the exported figure only at the quantities that have already gone wrong once, the label anchor and the arrowhead count. **This page's renderer is checked against nothing.** `prototype/check_page.js` asserts only that the map has at least eight paths and no `NaN` in its geometry, never which of the two branches ran. A step of [`tools/ci.ps1`](tools/ci.ps1) does invoke it — *"the browser prototype: template and builder agree, and the page is built and driven where it can be"* — but only where jsdom is installed, and jsdom is on no runner, so on every CI leg that clause is false and the harness does not run. No install, no network, no account — runs from a USB stick on a locked-down PC. Built by [`tools/build-web.ps1`](tools/build-web.ps1), which substitutes `{{WASM_BASE64}}`, `{{DEMO_GENBANK}}` and `{{BUILD_STAMP}}` and nothing else; not committed, because it is 257 KB of base64 that changes every rebuild. |
| [`reference/python/dna2gb.py`](reference/python/dna2gb.py) | Bulk `.dna` → GenBank converter. Superseded by `pl convert`, which also preserves sequence case (Biopython does not — see the file's docstring). |
| [`docs/DNA-FORMAT.md`](docs/DNA-FORMAT.md) | Empirical spec of the `.dna` container. Validated on a 41-file corpus (138 bp → 4.64 Mb). |
| [`reference/python/snapdna.py`](reference/python/snapdna.py) | Reader + writer, stdlib only. **Byte-exact round-trip on 41/41 files.** |
| [`reference/python/ab1_probe.py`](reference/python/ab1_probe.py) | ABIF (`.ab1`) chromatogram reader. Parses 374/394 real traces. |
| [`docs/PLAN.md`](docs/PLAN.md) | The architecture and roadmap this repo is built from. |
| [`bins/pl-mcp`](bins/pl-mcp) | **MCP server**, read-only, no dependencies — so an assistant can ask about a plasmid without being able to overwrite one. Seventeen tools over JSON-RPC on stdin and stdout; `no_tool_can_write_anything` holds the absence of a write tool by reading the tool names, because there is no undo across a process boundary. It ships in every release beside `pl` and `polylinker`, and `tools/check-msi.ps1` and `tools/check-archive.ps1` assert it is in the MSI and the archive on every push. Because it speaks stdio it has to share a machine with its client: Claude Desktop and Claude Code launch it, the browser and phone apps cannot, and reaching those would mean giving this server its first dependency and its first listening socket. [`docs/MCP.md`](docs/MCP.md) is the page to configure a client from — the install path per platform, the config entry, what each tool answers, and the eight things it cannot do. |
| [`crates/pl-py`](crates/pl-py) | **Python bindings** (PyO3, abi3), so a script already using Biopython can call the parts that are hard to get right without being rewritten. |
| [`docs/AUDIT-2026-07-28.md`](docs/AUDIT-2026-07-28.md) | A 123-agent audit of the whole workspace: 90 confirmed findings, 19 refuted, 90 of 90 fixed. Kept in the repo because the findings that mattered most were **checks that could not fail**, and that is worth being public about. |
| Windows installer | **`polylinker-<version>-windows-x64.msi`**, and since 2026-08-14 **`polylinker-<version>-windows-arm64.msi`** beside it — one package per architecture, because a PE is single-architecture and Windows has no `lipo`. Both come out of [`tools/build-msi.ps1`](tools/build-msi.ps1) and the one [`tools/installer/Polylinker.wxs`](tools/installer/Polylinker.wxs); the row below is about how much less is known about the ARM64 one. Installs for you alone by default — no administrator, no elevation prompt — with "for everyone" offered for machines where you are one. The installer itself contacts nothing, and it registers no service, no scheduled task and no auto-updater: nothing it puts on the machine ever runs on its own. ([`tools/ci.ps1`](tools/ci.ps1) fails the build if any network or scheduling facility appears anywhere under `tools/installer/`.) It **adds** Polylinker to the "Open with" list for eight sequence formats and takes none of them away from SnapGene or anything else you already use. The MSI carries no file list of its own: it is generated from the same `SHA256SUMS.txt` the archive is verified against, because a second list is how a licence text stops shipping. The readable [`Install-Polylinker.ps1`](tools/installer/Install-Polylinker.ps1) still ships inside the zip for anyone who would rather run something they can read. See [`docs/RELEASING.md`](docs/RELEASING.md). |
| Windows on ARM64 | **`polylinker-<version>-windows-arm64.zip` and `polylinker-<version>-windows-arm64.msi`** — the same two downloads x86-64 gets, from the same [`tools/release.ps1`](tools/release.ps1) and [`tools/build-msi.ps1`](tools/build-msi.ps1), with the same licence texts and the same `SHA256SUMS.txt` inside. Everything else in this row is what is **not** established about them, because this is the one platform in the table that has never been in a human being's hands. **The build happens on GitHub's free `windows-11-arm` runners and can happen nowhere else here.** `aarch64-pc-windows-msvc` is installed on the maintainer's machine and genuinely compiles the library crates; every binary crate stops at `linker 'link.exe' not found`, because a rustup target is a standard library and not a toolchain and the ARM64 MSVC linker was never installed. Cross-compiling was refused as the shipping path anyway: an artifact no machine of that architecture has executed is a guess with a checksum on it. **What runs on ARM64, on every commit:** `cargo fmt`, `cargo clippy`, the whole Rust test suite and the integration suites of `pl-fileio`, `pl-features`, `pl-draw`, `pl-design`, `pl-update` and `pl` — that leg is in `ci.yml`'s `test` job. **What does not:** [`tools/ci.ps1`](tools/ci.ps1), the gate this page counts the steps of, which runs on three legs and none of them is this one. So on ARM64 nothing checks the PE icon and version resources and nothing runs the differential oracles. **The archive and the installer are not in that list**: `ci.yml`'s `test` job packs the ARM64 zip, checks it from the outside, builds the MSI and installs, asserts and uninstalls it both per-user and per-machine, on every push and every pull request — those steps are guarded by `runner.os == 'Windows'` and not by architecture, so the ARM64 leg runs them too. This row, the row below it and `docs/RELEASING.md` all said the opposite until 2026-08-15 — that packaging happened only when a release was cut — which was the position x86-64 was in for six releases and had already stopped being true of ARM64 by the time it was written. **One consequence a user can actually hit, and one that was resolved by measuring it.** The resolved one: the Python extension module is *there*. `crates/pl-py` links against CPython, Windows resolves those symbols at link time, and whether the ARM64 runner carried an ARM64 CPython was an open question — an ARM64 archive is still permitted to ship without `polylinker.pyd` by declaring the omission in its own `SHA256SUMS.txt`, which [`tools/check-archive.ps1`](tools/check-archive.ps1) holds it to and prints either way, but it has not had to: the run this release was cut from logged `22 file(s), 8 licence text(s), the Python extension module present`, the same file count as the `windows-x64` zip. The one that was real, and is fixed in v0.11.1: **the ARM64 binaries of v0.11.0 did not have the static C runtime the x86-64 ones have.** `.cargo/config.toml` scoped `-C target-feature=+crt-static` to `x86_64-pc-windows-msvc` and declared nothing for `aarch64-pc-windows-msvc`, so all four ARM64 binaries imported `VCRUNTIME140.dll` — not part of Windows, redistributable needs administrator rights, the exact dependency that file exists to remove, on a machine whose owner may not be allowed to install it. Measured on the published v0.11.0 artifacts rather than inferred, with the x86-64 build of the same release clean on all four as the control. **Nothing went red, and that is the part worth keeping.** The step that asserts the absence of those imports was a step of [`tools/ci.ps1`](tools/ci.ps1), the gate runs on three legs and none is ARM64, so the one architecture whose flags were missing was the one architecture the check could not reach. v0.11.1 declares the flag for both triples and closes the gap that hid it: the scan moved to [`tools/check-crt.ps1`](tools/check-crt.ps1) so the ARM64 leg of `ci.yml` calls the same implementation on the staged payload on every push, and a new gate step reads `release.yml`'s matrix against `.cargo/config.toml` and fails any Windows platform whose triple has no `+crt-static` — a text comparison, so it runs on every leg including the ones that cannot build the artifact, and it fails before a build rather than after a release. **The `.msi` ships rather than zip-only on purpose**: half a platform reads to a user as a platform where the software does not really work, and it is also the file [`crates/pl-update/src/flow.rs`](crates/pl-update/src/flow.rs) hands over on Windows. `pl update` used to refuse outright on ARM64, and correctly — that table returns `None` for anything the release workflow does not build, so it declined rather than handing an ARM64 user an x86-64 installer; adding the entry and publishing the file are therefore one change, since an entry whose file does not exist turns a clean refusal into a 404. ARM64 Windows *emulates* x86-64, so these machines were never locked out and the `windows-x64` download has always run on them, more slowly; nobody has measured either build on one. See [`docs/RELEASING.md`](docs/RELEASING.md#windows-on-arm64), which is a table of exactly what this leg checks and what it leaves unchecked. |
| macOS disk image | **`polylinker-<version>-macos-universal.dmg`, since 2026-09-03**, beside the tarball rather than instead of it. Open it and drag `Polylinker.app` to Applications: the same three programs and the Python module inside a bundle with an icon and a name Finder shows, and every licence text under `Contents/Resources`. [`tools/build-dmg.sh`](tools/build-dmg.sh) stages the bundle from the same `SHA256SUMS.txt` the MSI is generated from, so it carries no file list of its own, and [`tools/check-dmg.sh`](tools/check-dmg.sh) mounts the result and holds the bundle to that manifest — every member with its recorded hash, nothing extra, the slices the platform label promises — on every push and on every release. On the push legs it also **launches the editor out of the mounted image** and requires it to exit cleanly; run 33763643129 logged `18 of 18 manifest member(s) present with their recorded digests`, `icon: 11 PNG entries` and `the editor opened a window from the mounted bundle and exited 0`. The icon is drawn from the same `polylinker.svg` as the Windows one, by [`bins/pl-gui/icon/build-icns.py`](bins/pl-gui/icon/build-icns.py) with nothing but the standard library, and pinned by sha256 like the `.ico`. What it does not do: it is **unsigned**, exactly like the tarball, so Gatekeeper refuses it and `xattr -dr com.apple.quarantine /Applications/Polylinker.app` is the remedy; it registers no file types, because the editor takes files from the command line and from drag-and-drop and nothing in winit or eframe delivers the event a Finder double-click on a document sends (checked in their sources rather than assumed); and `pl update` still fetches the tarball, because a disk image is neither run nor unpacked and teaching the updater a third kind is its own change. See [`docs/RELEASING.md`](docs/RELEASING.md#macos-notarisation). |
| Signing | **Code signing: not done, and not planned.** There is no code-signing certificate and no Apple Developer ID, and obtaining them is not on the roadmap — see [`docs/RELEASING.md`](docs/RELEASING.md), which states the decision and what it costs you at the download. That is the signature an *operating system* checks, so Windows and macOS go on saying they do not recognise the publisher, and a machine under someone else's policy may refuse the binaries outright. **Manifest signing: done, 2026-08-05.** `SHA256SUMS.txt` ships with an Ed25519 signature (`SHA256SUMS.txt.sig`) whose public key is compiled into the two programs that can use it, `pl` and `polylinker` (`pl-mcp`, the Python module and the wasm build do not carry it, because none of them can update anything), so a download can be traced to whoever holds the release key rather than merely to whoever served the page. Every release page prints the OpenSSL command to check it by hand, or `pl update` does it for you — it refuses everything that key did not sign. The private half is a GitHub Actions secret and is on no machine here. |
| Features database | **113 records as of release 2026.08.12, 89 reviewed and 24 proposed.** Machine-assembled from public sources, then signed off row by row; the 89 were signed on 2026-07-28, of the 21 added on 2026-08-10 one has been withdrawn by the curator and the remaining 20 have not been read by anyone, three more were appended on 2026-08-11, and a fourth on 2026-08-12 — none of those four has been read either. A row moves past `proposed` only when `features/SIGNOFF.tsv` names it with a sha256 of its content that still matches, so an approval lapses by itself when the row changes and the shipped set shrinks without anyone deciding to shrink it. That mechanism, not the current count, is what enforces "the tool may propose and never assert" — and the 24 are what it looks like when it works: they are in the repository, they are not in what `pl annotate` searches, and `--include-proposed` is the only way to see them. **It is not comprehensive, and the gaps are not small: the 89 rows the tool searches contain no promoter, no terminator and no origin of replication** — 89 against SnapGene's 1,367 — because those classes have no automatable source that gives a defensible boundary. Ten regulatory elements — six promoters, three terminators and a poly(A) signal — are now proposed and awaiting a curator; three of the promoters (T3, araBAD and human EF-1alpha) were added on 2026-08-11 after re-measurement contradicted the reasons they had been held for, and the mouse PGK promoter was added on 2026-08-12 **on the curator's instruction**, not because any rule changed — the stage had refused to promote it itself, and issuing it is a decision the program is not allowed to take. Each was appended so that no published id moved — [`features/PROPOSED.md`](features/PROPOSED.md) is that curator's worklist, and since 2026-08-11 every row in it carries the primary source that settles it and a recommendation — sign, withdraw, or a decision only a curator can make — with the decisions first and the arithmetic afterwards. The CMV enhancer was **withdrawn** on 2026-08-11 rather than signed: the promoter half of the block it belongs to was refused on the evidence, and shipping the enhancer alone tells a reader by omission that a CMV region has no promoter. Its id, `PLF:4006`, is retired rather than freed — the row's declaration stays in the build with the reason attached, so nothing else can ever be issued under that number. Five more were built and then refused, because two independent depositors have to draw the edges where we drew them before a row may call its boundary a consensus, and lac, tac, trc, the CMV promoter and the SV40 poly(A) signal are each corroborated by exactly one; origins are still untouched ([`features/README.md`](features/README.md) enumerates the rest). The desktop app and `pl methods annotate` both say so on screen, computed from the table rather than written down, because a user who watches `AmpR` light up and sees no `ori` will otherwise conclude their plasmid has none. `pl licences` prints the live count and the attribution, and since 2026-09-03 the two Liberation faces `pl export --png` embeds, with their OFL notice. |

### Getting your sequences out of `.dna`, today

The lock-in is the file format, and it is already broken. Nothing here uploads
anything.

```bash
cargo build --release
target/release/pl convert  "plasmids/**/*.dna" --to genbank -o converted/
target/release/pl info     plasmid.dna
target/release/pl digest   plasmid.dna --unique
target/release/pl blocks   plasmid.dna      # what the container is made of
target/release/pl checksum plasmid.dna      # SEGUID v2 identity
target/release/pl design   plasmid.gb --region 1204..2551   # a PCR primer pair
```

### Why there is a checksum command

A plasmid has no canonical form: rotation, strand choice, annotation order and
feature-name spelling are all free. So "is this the same molecule?" cannot be
answered by comparing files, and a GenBank diff produces false failures while
hiding real ones.

`cdseguid` is invariant under exactly the freedoms a circular duplex has, and
nothing else. Converting a `.dna` to GenBank and checksumming both gives the
same answer — which is what makes the conversion *provably* lossless rather than
merely plausible:

```text
pACYC184-Ppho-fab2-6his.dna   cdseguid=vdhk71L0TZ6x3sJznO5P3_jLRlw
pACYC184-Ppho-fa.gb           cdseguid=vdhk71L0TZ6x3sJznO5P3_jLRlw
```

No toolchain on the machine that has the files? Build the browser tool once and
carry it:

```powershell
.\tools\build-web.ps1        # -> prototype\dna-reader.html, one self-contained file
```

Open it, drop a file on it, press **Save GenBank**. No install, no admin rights,
no network — the wasm core is inlined, so it works over `file://` from a USB
stick.

GenBank is plain text and is read by ApE, UGENE, Benchling, Biopython and
SnapGene itself, so converting costs you nothing and un-strands your data.

### Building

`pl-core` has no dependencies, so `cargo build` needs no network. A linker is
the only external requirement.

- **Linux/macOS** — works out of the box.
- **Windows** — needs a linker. `rustup` does not ship one, and the failure is a
  confusing `linker 'link.exe' not found` deep in a build log. Install the MSVC
  toolset:

  ```powershell
  winget install --id Microsoft.VisualStudio.2022.BuildTools --exact --override "--quiet --wait --add Microsoft.VisualStudio.Component.VC.Tools.x86.x64 --add Microsoft.VisualStudio.Component.Windows11SDK.26100"
  ```

  A `--profile minimal` rustup install also omits clippy and rustfmt:
  `rustup component add clippy rustfmt`.

- **Windows on ARM64** — `rustup target add aarch64-pc-windows-msvc` is not
  enough, and the way it is not enough is worth knowing before you spend an
  afternoon on it. The target installs, `cargo check` passes, and every
  *library* crate in this workspace builds; then the first binary crate fails
  with the same `linker 'link.exe' not found` as above, because a rustup target
  is a standard library and not a toolchain. The ARM64 linker is a separate
  Visual Studio component,
  `Microsoft.VisualStudio.Component.VC.Tools.ARM64`, and without it an MSVC
  install has only `x64` and `x86` under `VC\Tools\MSVC\<ver>\bin\Hostx64\`.
  Nobody here has it installed, which is why ARM64 binaries come out of CI and
  out of nowhere else — see the ARM64 row in the table above, and
  [`docs/RELEASING.md`](docs/RELEASING.md#windows-on-arm64) for what that costs
  in evidence.

Verify a build end to end, including against real files:

```powershell
.\tools\verify.ps1 -Corpus "C:\path\to\your\plasmids"
```

That script checks for the linker first and prints the fix rather than letting
cargo fail obscurely.

Built and verified natively on **x86-64** Windows (MSVC 14.44, Rust 1.97.1) and
on **x86-64** Linux. The architecture is named because there is now a fourth
platform, `windows-arm64`, where the same sentence cannot be written: it is
built and tested by a runner and by no hands at all.

### What has been proven so far

- The `.dna` container is fully solved for reading. All 41 corpus files parse
  with **every byte accounted for**.
- Writing round-trips **byte-exactly** on all 41 files.
- Blocks 2 and 3 — jointly **78% of a typical file** — are regenerable caches
  (an enzyme recognition table and its cut-position index), not user data. A
  writer can omit them.
- Restriction digest agrees with Biopython on **5,587 cut sites across 33 real
  plasmids, with zero disagreements**, including circular wraparound.
- Parsing a 4.64 Mb genome takes **13 ms**; a 50-enzyme digest over it takes
  **287 ms in pure Python**. Compute is not the bottleneck — rendering is.
- `.dna` → GenBank conversion is **faithful on 41/41 files** — sequence,
  topology, feature coordinates, strand, multi-segment joins, colours and
  primer binding sites all verified against the source.
- The Rust reader and the independently written Python reader **agree on 41/41
  files**, across 79 features and 16.9 Mb of bases. Two implementations of an
  undocumented format agreeing is evidence; one agreeing with itself is not.
- **Biopython accepts every GenBank file `pl` writes** (41/41) and reads back
  matching coordinates, strands and joins. Biopython is the strict foreign
  parser standing in for ApE, UGENE and Benchling.
- `pl` **preserves sequence case; Biopython destroys it** in both directions —
  its GenBank writer lower-cases and its reader upper-cases, verified with
  Biopython on both ends. Seven contigs in the corpus carry soft-masked bases
  that only survive the Rust path.
- GenBank parsing covers **303/303 real files** and 2.26 M features, including
  three that declare a length but ship no bases, eight standalone annotation
  tracks with no `ORIGIN` block at all, and one that is 148 bytes of nothing —
  all classes Biopython either mis-reports or refuses outright.
- Content sniffing found **20 files whose extension lies**: four SCF and sixteen
  ZTR chromatograms named `.ab1`. This is why detection never trusts the
  extension.
- **SEGUID v2 checksums agree exactly with the reference implementation** (the
  Python `seguid` 0.2.1) on **148/148 sequences across all five forms and
  14.5 Mb** — generated palindromes, homopolymers, periodic and near-periodic
  sequences, and real molecules from the corpus.
- Rotating a real plasmid **preserves its `cdseguid`**, checked over 36
  rotations of 9 plasmids. The restriction-site set of a circular sequence is
  invariant under rotation, tested exhaustively over every rotation of several
  sequences and all 58 enzymes — the property `docs/PLAN.md` calls "where origin
  bugs live".
- On the 4.64 Mb *E. coli* genome (a 17.7 MB `.dna`): **70 ms** to parse and
  report and **590 ms** for a 50-enzyme digest on Linux; **103 ms** and
  **1,195 ms** natively on Windows. 30 MB peak RSS. **All four numbers are
  x86-64**, and every other timing on this page is too; no Polylinker build has
  ever been timed on ARM64, on Windows or anywhere else.
- The whole suite passes on **x86-64 Windows (MSVC) and x86-64 Linux**, from the
  same source, and this is a claim about machines somebody sat at. What
  `windows-arm64` has instead is a CI leg, which is a weaker thing and is
  described as one in the table above.
- The wasm build and the native binary **agree on 41/41 files**, and the GenBank
  they write is **byte-identical** on all 41. The browser page holds no parser of
  its own; there used to be a second implementation in JavaScript, and two
  implementations of an undocumented format is two things to keep correct.
- The wasm module declares **zero imports** — no JS glue, no `wasm-bindgen`, no
  runtime to trust.

### What the desktop window looks like, and why

The chrome -- colour, spacing, typography, rounding, shadow -- is a design system
shared with the author's other `eframe` application, so the two programs read as
one piece of software. It follows your desktop's light or dark setting by
default; the toolbar switch overrides that and is remembered, and **Help > Follow
the desktop's theme** hands it back.

Two things about it are decisions rather than taste, and both are held by tests
in [`bins/pl-gui/src/theme.rs`](bins/pl-gui/src/theme.rs):

- **The accent is the orange from the application's own icon, and it is a
  *pair*.** `#E69F00` is 2.25:1 on white -- half of what WCAG AA asks of text --
  so light mode uses `rgb(140, 97, 0)`, which is the same colour scaled by 0.609
  and therefore the same hue to a hundredth of a degree. The two swap roles with
  the theme: the bright value goes wherever it is the lighter of the two things
  being compared. No fill anywhere hardcodes its own foreground.
- **Every ink is measured against every surface it is actually painted on**, in
  both themes, and the surfaces are listed per role rather than in one blanket
  loop, so each entry can be pointed at the line of code that draws it. Two
  colours inherited from the other application did not clear AA here and were
  moved rather than copied.

Three typefaces are compiled in and none is downloaded: **IBM Plex Mono** for
sequence, **IBM Plex Sans** for everything else, and **Inter SemiBold** for
window and dialog titles only. Inter is deliberately kept out of both text
chains -- its capital `I` and its lowercase `l` are the same bare stem, and this
application's proportional text is enzyme names, where `AflII` and `Aflll` are
different answers. Every vendored face ships its licence beside the binary;
[`NOTICE`](NOTICE) records the version, the byte count and the SHA-256 of each.

The window opens at 1280 x 840 and will not go below **990 x 560** -- a minimum
set by measuring the toolbar rather than by choosing a round number: below it the
status line, which is where an export tells you what it dropped, runs out of room
entirely.

### A note on measuring a GUI from a script

If you screenshot or measure this app from a helper process on Windows, make
that process **per-monitor DPI aware first**:

```powershell
[Win32]::SetProcessDpiAwarenessContext([IntPtr](-4))
```

Without it Windows reports *virtualised* coordinates. On a 125% display a
1600×1050 window is reported as 1280×840, and a screenshot taken at those
numbers captures the top-left 80% of the window — which looks exactly like the
UI being clipped. That artifact cost real time here and produced a bug report
for a bug that did not exist. `PL_GUI_DEBUG_GEOMETRY=1` prints what the app
believes its own geometry is, which is the number to trust.

### One core, five surfaces

```
crates/pl-core ─ pl-enzymes ─ pl-fileio ─┬─ bins/pl        native CLI    (365 KB)
                                         └─ crates/pl-wasm wasm32        (150 KB)
                                                              └─ inlined into one HTML file
```

Correctness lives in one place. The CLI, the browser tool, the desktop app
([`bins/pl-gui`](bins/pl-gui)), the MCP server ([`bins/pl-mcp`](bins/pl-mcp)) and
the Python bindings ([`crates/pl-py`](crates/pl-py)) are distribution, not logic.
This said "any future GUI" and "three surfaces" until 2026-12-17, which stopped
being true the day the desktop app shipped; the diagram above is still only the
two targets whose sizes have been measured.

### What the sequence itself tells you

`pl seqstat` answers four questions about a construct that need no database and
no network:

```bash
pl seqstat plasmid.gb                    # bases, GC, GC3, and GC skew with --window
pl seqstat --protein --seq MKVLATGIVSRW  # mass, pI, A280, GRAVY, instability
pl seqstat plasmid.gb --codon --table 1  # codon counts, per-thousand, RSCU
pl seqstat plasmid.gb --repeats          # what will be hard to synthesise or keep
pl seqstat plasmid.gb --cpg              # CpG content, and islands if they mean anything
pl seqstat plasmid.gb --terminators      # where transcription may stop
```

The protein numbers are the ones a cloner needs *after* deciding a reading is
real: what the band runs at, and how to turn an A280 into a concentration. The
repeat scan reports the three shapes with a mechanism behind them — homopolymer
runs that a polymerase slips on, direct repeats that RecA deletes the middle of,
and inverted repeats that fold into a hairpin and stall synthesis.

**Every number carries what it was computed from**, which is not decoration.
Three of the four numbers this field gets wrong are wrong the same way, through
a denominator that quietly excluded something: `(G+C)/length` counts `N`s in the
denominator and not the numerator, so masking a region *lowers* the reported GC
of a sequence nobody edited. So a GC fraction here carries the bases it is over,
a mass carries how many residues it could not weigh, and the instability index
refuses rather than reading a residue the 1990 survey never measured as zero.

**CAI is deliberately not here.** It is defined against a reference set of highly
expressed genes from one organism and the answer changes with the reference;
shipping one would mean redistributing a codon usage database or inventing a
reference and not saying which. What is here is the half that needs no
reference — how this sequence spends its synonymous choices.

Agreement is checked against Biopython over 185 generated sequences, including
the ones that break naive code: empty chains, poly-aspartate whose pI is outside
the interval bisection can reach, chains holding `X`, and masked sequences where
the naive GC is wrong in a way that looks right.

### What changed between two sequences

`pl diff` compares two molecules and says what the difference *does*:

```bash
pl diff reference.gb clone.gb            # merged differences, with their effect on each CDS
pl diff reference.gb clone.gb --json     # the same, machine-readable
pl sanger clone.ab1 --ref reference.gb   # the same answer for a chromatogram
```

```
reference.gb → clone.gb
  3180 bp → 3179 bp   forward strand   99.97% identity
  1 difference, 1 coding region(s) altered

     1000  A → –   deletion, 1 bp
             in AmpR: frameshift at residue 101 of 287 (-1 bp)
```

Two things make this harder than a text diff, and both are failures that look
like confident answers.

**A circular molecule has no first base.** Two files of the same plasmid saved
by different programs routinely start at different points, and comparing them
directly reports that every base changed. `pl diff` rotates the query onto the
reference's origin and says so — *identical — the same sequence written from a
different origin* — which is the whole answer much of the time.

**A base position is not an answer.** `1432 C>T` does not say whether the clone
is usable; whether the protein survives does. Each difference is reported
against the coding regions the reference annotates, honouring `/codon_start`
and each feature's own `/transl_table`, and accounting for the strand a gene
sits on — so a change on a minus-strand gene is complemented before it is read
as a codon. Runs are merged first, because one thirty-base deletion is one
thing that happened and not thirty.

The consequence is computed by applying the change, re-extracting the coding
sequence and re-translating it, rather than by codon arithmetic: that is what
makes a substitution spanning a codon boundary, an indel at a splice junction
and a minus-strand gene all come out right without three separate cases. It is
the same function behind `pl diff`, `pl sanger`, the GUI's Reads panel and the
MCP server's `compare_molecules`, so no two of them can reach different
conclusions about one pair of files.

### How to make a protein change

`pl mutate` answers the question a site-directed mutagenesis starts with —
*which bases do I change, and how will I know a clone worked?*

```bash
pl mutate plasmid.gb --cds AmpR --residue 44 --to A   # the codons that give alanine there
pl mutate plasmid.gb --residue 44 --silent            # recode in place, protein unchanged
pl mutate plasmid.gb --residue 44 --to A --json       # the edits, machine-readable
```

```
AmpR · residue 44 of 287: P → A
  CCT → GCT   1 base   RSCU 1.41   19.52/1000   missense
    831C>G
    screen: XhoI gained at 831 (0 → 1 cut(s)), with residue 45 recoded AGG -> CGA (5 bp apart)
```

Three things it does that a codon table does not.

**It ranks by least damage, then fewest bases.** Both matter and they disagree:
at residue 1 of a gene, `ATG → GCG` delivers the alanine asked for *and* loses
the start codon, so it is reported as `StartLost` rather than offered as the
one-base answer. The effect of every candidate is measured by applying it and
re-translating — the same `pl_sanger::consequence` path behind `pl diff` and
`pl sanger` — not inferred from the codon.

**It prefers the codons this molecule actually uses.** RSCU and per-thousand
come from the CDSs annotated in the file in front of you, honouring each one's
`/codon_start` and `/transl_table`, so the recommendation suits the host the
construct was built for rather than a table of *E. coli* averages.

**It finds a way to screen the clones on a gel.** The `screen:` line is a
restriction site that a *silent* companion change within five residues creates
or destroys — a diagnostic digest instead of a sequencing reaction. The sites
are found by **digesting the patched molecule** and comparing cut counts, not
by predicting them, and a companion is only offered once it has been checked
for consequences in **every** CDS in the file: a change silent in its own gene
can be missense in an overlapping one, and on a plasmid with nested reading
frames that is not a hypothetical.

Nothing is written. The GUI's **Plan a change…** button, beside *Copy protein*
in the Features panel, is the same engine, and the MCP server exposes it as
`plan_mutation`.

## Try it

Open [`prototype/dna-reader.html`](prototype/dna-reader.html) in any browser and
drop a file on it. Nothing is uploaded; there is no server.

**Test .dna** writes a `.dna` from scratch that deliberately omits the two
derived cache blocks — the open experiment in
[`docs/DNA-FORMAT.md` §4](docs/DNA-FORMAT.md). If SnapGene opens it, write
support is essentially solved.

Run the checks yourself:

```bash
python reference/python/tests/test_roundtrip.py "your/**/*.dna"
python reference/python/tests/validate_digest.py "your/**/*.dna"   # needs biopython
node prototype/check_page.js "your/**/*.dna" "your/**/*.gbk"       # needs jsdom
```

## Compatibility

Polylinker aims to read SnapGene `.dna` files and to write them for the common
case. GenBank is the canonical interchange format and the default save format,
because it is lossless for nearly everything Polylinker models and SnapGene
reads it. That sentence said "lossless for everything" until 2026-09-03, and
two exceptions are worth naming: a primer's free-text **description** has
nowhere to go in GenBank and is dropped, and a primer with **no binding site**
cannot be expressed at all and is dropped with a warning. Primers themselves
survive — the reader promotes the `primer_bind` form this writer emits back
into primers — and until that date they did not, arriving as ordinary
features.

Where `.dna` write support is imperfect it will say so, in the save dialog, per
block. A writer that silently drops what it does not understand is the worst
possible outcome and will never ship here.

### What the editor needs to run, and what needs nothing

`polylinker`, the window, asks for **OpenGL 2.0 or newer**, and when that is
refused it falls back by itself to **Direct3D 12 or Vulkan** and tries again.
Any machine with a graphics driver satisfies one of the two.

The fallback exists for one platform in particular. **Windows on ARM ships no
OpenGL driver at all** — the GPU offers Direct3D and Vulkan, so Windows answers
a GL request with its own software renderer, which is OpenGL 1.1, and
`egui_glow` refuses below 2.0. Those machines do have Direct3D 12 natively, so
the second attempt is the one built for them and needs nothing installed.
Microsoft's *OpenCL and OpenGL Compatibility Pack* solves the same problem from
the other end, by translating OpenGL onto Direct3D 12, and remains a valid
alternative.

**A virtual machine may well work, and the fallback is why.** Measured
2026-08-17 in a Windows-on-ARM guest whose adapter reports Direct3D feature
level 11_1 on WDDM 1.2: `PL_GUI_RENDERER=glow` is refused and raises the error
dialog, `PL_GUI_RENDERER=wgpu` starts and works. No OpenGL, a working wgpu
backend, so that guest runs *only* because the second attempt exists. Until
2026-08-17 this paragraph said the opposite — no Direct3D 12 either, and nothing
inside the guest could help — which was inferred from those two dxdiag lines
rather than measured, and was wrong: feature level and driver model did not
predict what wgpu would find. If both backends are refused, turn on 3D
acceleration in the VM, or run Polylinker on the host.

glow is tried first on every platform, because it is the backend every working
installation has actually exercised and, until 2026-09-03, **no CI leg anywhere
launched this program**. Since then `ci.yml`'s `gui-smoke` job opens the window
on each backend in turn and closes it from the first frame (`PL_GUI_SMOKE=1`):
on `ubuntu-latest` under Xvfb — Mesa's software OpenGL for glow, its software
Vulkan for wgpu — and on `macos-latest` on Apple's OpenGL and Metal. **All four
launches have been seen green on hosted runners**, in run 33763643129: the
Vulkan one reported `driverID = DRIVER_ID_MESA_LLVMPIPE` and `deviceName =
llvmpipe (LLVM 20.1.2, 256 bits)`, so it really was Mesa's software Vulkan and
not the GLES backend wearing wgpu's name. The Linux leg was written from the
packages' documentation and its first two runs went red, which is the argument
for having it: the editor opens its input libraries by name at run time, and
`libxkbcommon-x11-0` was on no runner. That is a Linux software adapter and one
Apple GPU, not a Windows driver, and no Windows leg launches it.
`PL_GUI_RENDERER=wgpu`
or `=glow` pins one and disables the fallback, which is how to exercise the other
on a machine where the first succeeds, and is what that job sets.

When the editor cannot start it says so — a dialog if it was double-clicked, and
on stderr if it was run from a terminal. It exited **silently** until this was
fixed, because a Windows GUI build has no console for the message to reach: the
program had diagnosed itself correctly and had nowhere to put the sentence. That
is `report_startup_failure` in [`bins/pl-gui/src/main.rs`](bins/pl-gui/src/main.rs),
and it is the reason this section exists.

**`pl` needs no graphics driver of any kind.** Everything except the window
works without one — convert, digest, checksum, design, orfs, find, and the SVG,
PDF and PNG figures — which is the answer on a machine that can run neither
backend.

## Citing this

[`CITATION.cff`](CITATION.cff) holds the metadata, and GitHub reads it for the
"Cite this repository" button. Name the version you ran — `pl --version` prints
it and the commit, and [`CHANGELOG.md`](CHANGELOG.md) says what was in each one.

**There is no DOI.** One would come from archiving a release to Zenodo, which
nobody has done, so a citation here resolves to a repository and a version
number and not to an identifier. The `doi:` field is absent from `CITATION.cff`
rather than empty, because an identifier that resolves to nothing is worse than
none.

## Licence

**MIT OR Apache-2.0 for code**, at your option — `LICENSE-MIT` and `LICENSE`,
which is the Apache-2.0 text. Both are committed and both ship inside every
archive. Until 2026-08-06 only the Apache half was in the repository while
`Cargo.toml`, the release notes and `packages/circular-map/package.json` all
offered the choice, which is not a choice.

The features database is **CC BY 4.0** and is in this repository, in
[`features/`](features), with its own [`features/NOTICE`](features/NOTICE) that
must travel with any copy of it. The benchmark is **CC0** and is in this
repository too, in [`bench/`](bench). Neither is in a separate repository. This
paragraph said both would be, in the future tense, after both had already
landed here.

**No restriction-enzyme database is redistributed here.** What ships is 58
enzymes in `crates/pl-enzymes` — 50 Type IIP and the 8 Type IIS ones Golden Gate
needs — transcribed from published references. Their sites and cut geometry were
cross-checked against Biopython's REBASE-derived tables, which is a check and not
a source: a cut coordinate is a measurement, and Biopython's code carries a
licence while the numbers do not. See [`PROVENANCE.md` §3](PROVENANCE.md) and the
Data section of [`NOTICE`](NOTICE).

REBASE itself is the database real work wants — 58 enzymes is a teaching set,
and `pl methods digest` says so in the paragraph you would paste into a paper.
It carries terms of its own, and **it has not been licensed and is not
distributed here.** `NOTICE` records that it would arrive in a separate package
under those terms; that package does not exist. This paragraph said the opposite
until 2026-08-06 — that enzyme data "is REBASE, redistributed under its own
terms with its own `NOTICE`" — which claimed a redistribution relationship with
a database this project has never obtained, and pointed at a `NOTICE` that says
the reverse.

## Trademarks

SnapGene is a trademark of GSL Biotech LLC. Benchling, Geneious, Gibson
Assembly, NEBuilder, In-Fusion, Gateway and TOPO are trademarks of their
respective owners. This project is not affiliated with, endorsed by, or
sponsored by GSL Biotech, Dotmatics, Siemens, or any other company named here.
References to these marks are nominative and descriptive only.

See [`TRADEMARKS.md`](TRADEMARKS.md) and [`PROVENANCE.md`](PROVENANCE.md).
