# Releasing

## What is done, and what is not

`tools/release.ps1` builds the binaries, records the commit and toolchain, and
writes `SHA256SUMS.txt`. It has a `-WindowsCert` path, which nothing here uses,
and on every platform it prints in so many words that it signed nothing. It runs
on every platform this project ships for and produces one archive per platform
*label*; `.github/workflows/release.yml` runs it on four GitHub runners — three
operating systems, with Windows appearing twice because a PE is
single-architecture and there is no `lipo` to join x86-64 and ARM64 into one
file — and attaches the four results to a release.
[Cutting a release](#cutting-a-release) is the procedure.

The fourth label, `windows-arm64`, is the newest and the one least is known
about; [Windows on ARM64](#windows-on-arm64) is what it does and does not
establish, and that section is worth reading before quoting any sentence in this
file at an ARM64 user.

**The builds are unsigned, and that is a settled decision rather than a gap.**
Code signing is not planned work here: not deferred, not blocked on money, and
not waiting on an entity that could hold a certificate. No sentence in this file
describes an interval before a signature arrives, because there is no such
interval. What a certificate buys is a publisher name the operating system
already recognises; Polylinker ships without one, and both Windows and macOS
tell the user so in their own words.

What that costs the person who downloads a build is [set out in full
below](#what-an-unsigned-build-costs-the-user), because it is their problem and
not the maintainer's. `SHA256SUMS.txt` is the integrity guarantee; publish it
beside the binaries.

Since 2026-08-05 that manifest is itself **signed**, with an Ed25519 key whose
public half is compiled into the two binaries that can check it, `pl` and
`polylinker` — see [The manifest is
signed](#the-manifest-is-signed). Be precise about what the two things buy,
because they are easy to conflate and the decision above is untouched by the
signature:

* A **checksum alone** proves a download matches what the release page says. It
  says nothing about who wrote the release page.
* The **signed manifest** proves the checksum table came from whoever holds the
  release key. That is a statement about origin, and it is the one an updater
  needs, because an attacker who controls the server controls the checksums too.
* **Code signing**, which this project does not do, is what an *operating
  system* checks. Windows and macOS have never heard of the release key and go
  on saying so.

### What an unsigned build costs the user

Both look exactly like what malware looks like, which is the real cost. An
academic tool asking a labmate to click past a security warning is teaching a
bad habit, so the shipped text does not do that on either platform.

**Windows.** SmartScreen shows *"Windows protected your PC"* on first run.
Dismissing it is one click and the words for that click appear nowhere in
anything this project ships — not in `README-WINDOWS.txt`, not in the release
notes. What the shipped text says instead is what the warning means (Windows
does not recognise the publisher; it has not found anything wrong with the
file), what the checksum does and does not prove, and that a managed machine
refusing it outright is a question for the administrator rather than something
to work around.

**macOS.** Gatekeeper refuses a downloaded, unsigned, un-notarised binary and
says *"cannot be opened because the developer cannot be verified"*. The dialog
offers only *Move to Bin* and *Cancel*.

The remedy that is shipped is the honest one: macOS tags browser downloads with
an extended attribute named `com.apple.quarantine`, and that tag is what
Gatekeeper is reacting to, so remove it from the files that were extracted.

```sh
xattr -d com.apple.quarantine polylinker pl pl-mcp polylinker.so
```

and, for the `.dmg` (since 2026-09-03), from the bundle dragged out of it — a
bundle is a directory, hence `-r`:

```sh
xattr -dr com.apple.quarantine /Applications/Polylinker.app
```

Not right-click → Open, which is the usual advice. It works, but it is one
gesture that means "I have decided to trust this" applied identically to
software the user checked and software they did not — the same click-through
habit the Windows paragraph above refuses to teach, wearing a different shape.
The command names exactly which files are being exempted and leaves Gatekeeper,
SIP and every other program on the machine untouched. `README-MACOS.txt` and
the release notes both carry it, with that explanation.

**Linux.** No equivalent expectation, so nothing to explain away. The thing a
Linux user does need to be told is the glibc floor, which is a different kind of
honesty — see below.

## Cutting a release

One tag. Everything else follows from it.

```sh
# 1. Bump the version. There are NINETEEN copies of it, all in Cargo.toml:
#    [workspace.package] version, plus a version= pin on each of the eighteen
#    intra-workspace path dependencies. It is one per crate, so ADDING A CRATE
#    CHANGES THIS NUMBER -- it read SEVENTEEN and sixteen until pl-seqstat
#    landed and EIGHTEEN and seventeen until pl-mutate did, and the grep below
#    is the only thing that would have caught either.
#    This line used to read "there is
#    exactly one copy of it", which is what a reader would conclude from the
#    [workspace.package] key alone -- and following it literally leaves a tree
#    where step 4's tag check passes while every crate still demands the old
#    version. Change them together, then let the lockfile follow. The two
#    numbers below are the release you are LEAVING and the one you are CUTTING
#    -- substitute both; they are written concretely because a placeholder is
#    the thing people paste by accident, and they are one release behind the
#    moment a release lands:
sed -i 's/version = "0.19.0"/version = "0.20.0"/g' Cargo.toml
#    Then check it took, because a typo in the left-hand side is a silent no-op.
#    BOTH greps, and they used to be one: the old line ran only the NEW-version
#    count and left "and 0.7.0 must print 0" as a comment, which is the half that
#    catches a sed that matched nothing. `grep -c` exits 1 when it prints 0, so
#    run them as two commands rather than chaining them with &&:
grep -c 'version = "0.20.0"' Cargo.toml   # must print 19
grep -c 'version = "0.19.0"' Cargo.toml   # must print 0
cargo update --workspace   # rewrites Cargo.lock; do not hand-edit it
#    Then CITATION.cff (version: and date-released:) and CHANGELOG.md, which
#    are the two files a tag does not update and nothing checks.

# 2. Green gate, locally, on the commit you are about to tag. Optional now --
#    see below -- but it is twenty minutes of your machine against a round trip
#    through a runner, and the failure messages are the same ones.
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
pwsh -NoProfile -File tools/ci.ps1

# 3. Commit, push, and let CI go green. TWELVE checks off seven job definitions
#    -- `the gate (tools/ci.ps1)` three times, `test` THREE times since the
#    ARM64 port added a windows-11-arm leg to it, `gui-smoke` twice since
#    2026-09-03, and one each of `reconcile`, `msrv`, `wasm` and `oracles`. It
#    was nine until 2026-08-14 and ten until 2026-09-03. The ones that matter
#    here are the three gate legs -- which run the whole of step 2 on
#    windows-latest, ubuntu-latest and macos-latest, with the oracles, node, the
#    wasm target and (on Windows) WiX installed, and fail if any step skips
#    without a declared reason or if the corpus skips are not exactly
#    .github/ci-expected-skips.txt -- and `reconcile`, which compares the three
#    legs and fails if any step ran on none of them.
#
#    THE GATE IS STILL THREE LEGS AND NONE OF THEM IS ARM64. windows-11-arm is a
#    leg of `test`, not of `gate`, for reasons ci.yml's header sets out, so
#    "the gate passed" means "passed on x86-64 Windows, x86-64 Linux and Apple
#    Silicon" and says nothing whatever about aarch64. What ARM64 does get is
#    the subject of the Windows on ARM64 section below, and it is less.
#
#    Cutting the release on a branch and opening a pull request is how those
#    twelve are read before anything is tagged; `on: pull_request` runs the
#    same workflow. Nothing below is reachable from a branch, so nothing is
#    published by getting this wrong.

# 4. Tag, on main, after the release commit has landed there. This is the only
#    step that publishes anything.
git tag -a v0.20.0 -m "Polylinker 0.20.0"
git push origin v0.20.0
```

### Step 2 is no longer the only thing standing between a tag and a red gate

It was, for six releases, and it did not work.

Until 2026-08-09 this document named `pwsh -NoProfile -File tools/ci.ps1` as
step 2 and **no workflow ran it**. It appeared in `.github/workflows/ci.yml` six
times, every one of them on a comment line. It had been failing on a clean tree
since v0.1.2 — two steps asking a question the tree no longer answered — and
v0.1.2, v0.1.3, v0.2.0, v0.3.0, v0.3.1 and v0.3.2 were all tagged with it red,
because the only evidence either way was a terminal on one machine and nobody
had a reason to look at it between releases.

`ci.yml` now has a `gate` job. It runs this exact file — since 2026-08-10 on
`windows-latest`, `ubuntu-latest` and `macos-latest`, and still exactly those
three after the ARM64 port, which put its leg in `test` instead — with
everything the gate's preconditions ask for installed first: the eleven Python oracles, Node
24, the `wasm32-unknown-unknown` target, `packages/circular-map/node_modules`,
and, on Windows, the WiX Toolset and a `dist/` assembled by
`tools/release.ps1` so that the two MSI steps have something to read. It passes
`-ExpectedSkips`, so a step that skips **without a reason its own precondition
declared** turns the build red — which matters more than it sounds, because the
gate's whole design is that
a missing dependency is a grey SKIP rather than a failure. On a workstation that
is right. On a runner it is how a green check comes to mean nothing, and it is
the precise mechanism by which the gate passed for six releases **with six steps
skipped** — the wasm-versus-native comparison, both chromatogram oracles, digest
versus Biopython on real plasmids, the Rust-versus-Python reader, and the MSI
install test — and no line anywhere said so.

Five of those six are on the expected list, all for the same reason: they need
real `.dna` and `.ab1` files, and a lab's plasmids are not ours to publish. The
sixth, the MSI install test, now runs.

So step 2 is a convenience and step 3 is the gate. Run step 2 anyway when you
are about to tag — the release jobs are the expensive place to find out — but
the number that decides whether this tree is releasable is no longer one that
only one machine can produce.

`.github/workflows/release.yml` triggers on `v*`. It also has a
`workflow_dispatch` trigger, which runs the four builds and leaves the archives
on the run as workflow artifacts **without** creating a release — that is how
you answer "would this release build?" without spending a tag. On ARM64 it is
also the only way to answer "would this build at all?", because there is no
machine here that can try.

### What the workflow does

Four jobs in a matrix, `fail-fast: false` so one platform failing does not hide
the other three, and a fifth job that publishes only if all four produced
something.

| Runner | Label | Archive |
|---|---|---|
| `windows-latest` | `windows-x64` | `polylinker-<version>-windows-x64.zip` |
| `windows-11-arm` | `windows-arm64` | `polylinker-<version>-windows-arm64.zip` |
| `ubuntu-latest` | `linux-x64` | `polylinker-<version>-linux-x64.tar.gz` |
| `macos-latest` | `macos-universal` | `polylinker-<version>-macos-universal.tar.gz` |

The two Windows rows each additionally produce an `.msi` — the archive column is
the archive, not the whole output — and neither Windows job passes
`-PlatformLabel`: `tools/release.ps1` derives `windows-x64` and `windows-arm64`
itself from `RuntimeInformation.OSArchitecture`, which it has done since before
either runner existed in this matrix, so the two `Package` steps are one line
shared between them rather than two lines that could disagree.

Every job:

1. **Checks the tag against `Cargo.toml`** before building anything. A `v0.2.0`
   tag on a tree that still says `0.1.0` would publish four archives named
   `0.1.0` under a release called `v0.2.0`, each carrying the wrong number in
   its own manifest. This fails in a minute rather than in twenty.
2. Builds and packages by running **`tools/release.ps1`** — the same script the
   local gate runs.
3. Runs **`tools/check-archive.ps1`** over the archive.
4. Uploads the archive and its `.sha256`.

The publish job re-downloads all four, re-checks each sidecar and re-runs
`check-archive.ps1` on the bytes that will actually be attached (an upload and a
download sit in between), writes one cross-platform `SHA256SUMS.txt` over the
four archives and the two MSIs, **signs it**, renders `tools/release-notes.md`,
and calls `gh release create --verify-tag`. `gh` is preinstalled on the runner, so
no third-party action is in the trust path.

**If that job fails, re-run it.** Since v0.15.0 the publish step attaches to a
release that already exists rather than refusing to start, so **Re-run failed
jobs** in the Actions UI is the remedy and not a second copy of the same error.
Before that it was not: `gh release create` refuses a tag that anything already
occupies, so a publish that failed after creating the release -- or a tag
someone had already made a release for by hand -- could never be retried, and
the archives sat finished on the run while `/releases/latest/download/` answered
404. The retry sets the title and notes the same way and uploads with
`--clobber`, so it converges on the release a first-time success would have
produced. `--verify-tag` stays on the create path; a release cannot exist
without a tag, so the upload path cannot invent one.

### The manifest is signed

`SHA256SUMS.txt.sig` is 64 raw bytes: an Ed25519 signature over
`SHA256SUMS.txt`, made with the release key. It is **not** code signing. The
executables are unsigned and neither operating system recognises them, for the
settled reason at the top of this file.

The public half is compiled into `pl` and `polylinker`, as
`pl_update::RELEASE_PUBLIC_KEY` in `crates/pl-update/src/lib.rs`:

```
5a53cfdab24df9b4d8e918aed8e03338bdcac10b073a6f59d21d3ee9836be3b7
```

**Those two, and not every shipped artifact.** `bins/pl-mcp`, `crates/pl-py`
and `crates/pl-wasm` do not depend on `pl-update` at all, so they carry neither
the key nor any code that could use it — check their `Cargo.toml` files rather
than taking this sentence's word for it. That is the right way round: a
read-only MCP server able to fetch and verify a release is a read-only MCP
server able to fetch one. Prose that says "compiled into every binary" is
therefore wrong, and was in four files here until 2026-08-06.

That is requirement 3 of the four below, and the reason is in that crate's
module doc: a key fetched from the same server as the file it checks proves
nothing about an attacker who controls the server. The private half is a GitHub
Actions secret, `POLYLINKER_RELEASE_KEY`, holding the base64 of its 32 raw
bytes. It is on no developer machine and in no file in this repository, and
`crates/pl-core/src/ed25519.rs` verifies but deliberately cannot sign.

Four things about how the publish job handles it, each a rule rather than an
implementation detail:

* **No secret, no release.** The job's first step fails if
  `POLYLINKER_RELEASE_KEY` is unset or blank. An unsigned manifest is exactly
  the "checksum from the same server" that requirement 2 rejects, so publishing
  one is worse than publishing nothing.
* **The key is reconstructed into `$RUNNER_TEMP`**, outside the checkout, and
  deleted by an `if: always()` step that then checks it is gone. It is never
  echoed, and the derived PKCS#8 form is passed to `::add-mask::`, because
  GitHub masks the secret's own text and knows nothing about a value computed
  from it.
* **The signature is verified in the same job, before publishing**, against the
  public key read out of `crates/pl-update/src/lib.rs` — the key that ships,
  not a second copy pasted into YAML. A signature nothing can check must not
  reach the release page.
* **That verification is proved able to fail**, in the same step, by re-running
  it against a copy of the manifest with a line added. It must be refused.

`cargo test -p pl-update` runs in the publish job as well, so the base64
constant the workflow reads is established to equal the byte array the binaries
carry on the commit being released, rather than on whatever commit last ran CI.

Rotating the key means editing the constant, cutting a release, **and** every
user installing it by hand: copies already installed trust the old key and there
is no revocation channel, because a revocation channel is a network call. That
cost is the subject of [There is no auto-updater, on
purpose](#there-is-no-auto-updater-on-purpose).

To review before the world sees it, add `--draft` to that call. It is not the
default, because a draft nobody remembers to publish looks exactly like a
release that failed.

### Why one script and not two

`tools/release.ps1` is platform-aware rather than split into a Windows script
and a Unix script. Three things in it are platform-specific — the `.exe` suffix,
the name CPython will load an extension module under, and zip versus tar.gz —
and one thing in it is not: the `$notices` array, which is the list of licence
texts that four licences require to accompany every copy. That list has drifted
from what actually shipped twice, on 2026-08-03 and 2026-08-04, and the thirty
lines of comment above it are the record. A second script is a second copy of
that list, and `tools/ci.ps1` would exercise one of them.

The same argument governs the workflow: no job in `release.yml` assembles an
archive. `tools/ci.ps1` enforces it, by failing if `tar -c`, `Compress-Archive`
or `zip -r` appears anywhere in that file.

### macOS: one universal binary

`macos-latest` is Apple Silicon. The Intel slice is cross-compiled on the same
runner (`rustup target add x86_64-apple-darwin`, then `lipo -create`) rather
than built on a second, Intel runner.

- **Why not arm64 only.** An Intel Mac is still ordinary lab equipment, and
  "this download does not work on my machine" is where a first release loses
  people.
- **Why not two artifacts.** It doubles the choice the user has to get right, on
  a release page they are reading because they are not a software person.
- **Why not an Intel runner.** `macos-*-intel` and the `-large` images are
  billed even for public repositories. `lipo` on the free arm64 runner is not.
- **What it costs.** A second full LTO build — the slowest job in the matrix by
  some distance — and roughly double the size of the three executables. That is
  the price of one download.

`polylinker.so` is joined the same way, and is importable on both architectures.

### Windows on ARM64

**This is the platform this project knows least about, and the honest version of
that sentence is longer than the feature.** Read this section before repeating
anything else in this file, in the README or in the release notes at somebody
running Windows on ARM.

**The editor's graphics requirement is the one thing about this platform most
likely to reach you as a bug report.** Windows on ARM ships no OpenGL driver —
the GPU exposes Direct3D and Vulkan, and a GL request is answered by Windows'
own software renderer at OpenGL 1.1 — while `eframe`'s `glow` backend refuses
below OpenGL 2.0. Until v0.12.1 that was the end of it: the program stopped, and
said nothing at all, because a `windows_subsystem = "windows"` build has no
console for the message to reach.

Both halves are now addressed, and they are separate changes worth keeping
apart. `bins/pl-gui` compiles **wgpu as a fallback**: glow is tried first on
every platform, and only if it fails to start is Direct3D 12 or Vulkan tried
instead — which is the path these machines are built for and needs nothing
installed. And any failure is now *reported*, through `report_startup_failure`.
Microsoft's *OpenCL and OpenGL Compatibility Pack* remains a valid alternative
for a user who prefers it; it solves the same problem from the other end.

The case neither fixes is an adapter offering **no OpenGL, no Direct3D 12 and no
Vulkan**, and the honest answer there is `pl`, which needs no graphics driver of
any kind. **A virtual machine is not automatically that case.** Measured
2026-08-17 in a Windows-on-ARM guest at Direct3D feature level 11_1 on WDDM 1.2:
`PL_GUI_RENDERER=glow` is refused, `PL_GUI_RENDERER=wgpu` runs. The fallback is
precisely what makes that guest work.

Until 2026-08-17 this section said that guest was the hopeless case — no Direct3D
12, nothing installable inside it — which was read off two dxdiag lines rather
than measured, and was wrong. Feature level and driver model did not predict what
wgpu would find, so neither belongs in a claim about whether this program starts.
Measure with `PL_GUI_RENDERER`; it exists for this.

Three things follow for a release. The caveat is stated in the release notes and
in `README-WINDOWS.txt`, and **`tools/ci.ps1` requires the phrases `OpenGL 2.0`
and `Direct3D 12` to survive in the notes**, so a rewrite cannot quietly drop it.
**Until 2026-09-03 nothing in CI launched the GUI, on any leg, on any platform**,
so neither the requirement nor the fallback was exercised by the pipeline —
`PL_GUI_RENDERER=wgpu` was the only way to make the second backend run, and it
had to be done by hand. Since then `ci.yml`'s `gui-smoke` job launches the editor
twice per leg with `PL_GUI_SMOKE=1` closing the window from its first frame: on
`ubuntu-latest` under Xvfb, `PL_GUI_RENDERER=glow` on Mesa's software OpenGL and
`PL_GUI_RENDERER=wgpu` on its software Vulkan, and on `macos-latest`, glow on
Apple's OpenGL and wgpu on Metal. The macOS leg of the `test` job also launches
the editor from inside the mounted `.dmg` the same way
(`tools/check-dmg.sh --launch`). Since 2026-09-06 that first frame also reads
the Dock icon back: from the bundle it must be the `.icns` and not eframe's
64 px bitmap, from the bare binary the reverse, or the program exits 3
(`bins/pl-gui/src/macdock.rs`).

**All five launches are green on hosted runners as of run 33763643129**
(2026-09-03), and the wgpu one names its driver: `DRIVER_ID_MESA_LLVMPIPE`,
`deviceName = llvmpipe (LLVM 20.1.2, 256 bits)`, against a Vulkan instance of
1.3.275 — Mesa's software Vulkan, which is what that step claims to exercise
rather than its GLES-over-EGL backend. Getting there took two red runs and both
are worth recording, because each was a real defect rather than a flaky
runner. The first died at startup on `libxkbcommon-x11.so`: the editor opens
its graphics and input libraries by name at run time, every leg until then had
only ever BUILT it, and `libxkbcommon-dev` does not bring
`libxkbcommon-x11-0`. `README-LINUX.txt` had named that package to users since
it was written and nothing checked that CI agreed. The second was a file name
— `lvp_icd.x86_64.json` is the upstream Mesa spelling and Ubuntu ships
`lvp_icd.json` — caught in one line because that step asserts its driver file
exists and lists the directory when it does not.

That is a Linux software adapter and an Apple GPU, not a Windows-on-ARM driver,
so **the fallback is still the least-tested code in the program where it
matters**: it is reached only where the first backend has already failed, which
is a machine no contributor owns.

**It is built natively, on GitHub's `windows-11-arm` runners, and cross-building
was rejected rather than merely not chosen.** Those runners are free for public
repositories, as this one is, so the argument that killed a second macOS runner
— *`macos-*-intel` and the `-large` images are billed even for public
repositories* — does not apply here and the native option is the cheap one as
well as the right one. It is the right one for a reason that has nothing to do
with money: a cross-built binary that no machine of that architecture has ever
executed is a guess with a checksum on it. `lipo` is defensible on macOS because
the arm64 slice is built and *tested* on the runner and the x86-64 slice rides
along inside the same file; nothing equivalent is available on Windows, where a
PE holds one architecture and the second artifact is a second artifact.

**Nobody here can produce an ARM64 binary at all, which is why CI is not a
convenience.** `rustup target add aarch64-pc-windows-msvc` succeeds on the
maintainer's machine and the target genuinely compiles this workspace's library
crates. Every *binary* crate then fails with `linker 'link.exe' not found`: a
rustup target is a standard library, not a toolchain, and the ARM64 linker is a
separate Visual Studio component
(`Microsoft.VisualStudio.Component.VC.Tools.ARM64`). Measured on that machine,
its MSVC install offers `x64` and `x86` under
`VC\Tools\MSVC\<ver>\bin\Hostx64\` and no `arm64`. So there is no local
rehearsal of an ARM64 release and no local reproduction of an ARM64 bug report.
"Would this compile?" is answered on every pull request by the `test` leg, which
does a full `cargo build --workspace --release`. "Would this *package*?" is not:
`workflow_dispatch` on `release.yml` is the only thing anywhere that runs
`release.ps1`, `check-archive.ps1`, `build-msi.ps1` and `check-msi.ps1` on this
architecture without spending a tag, and it is worth spending before one.

**Both the zip and the MSI ship, and shipping only the zip was considered and
refused.** The MSI is the file [the release notes tell a Windows reader to take
first](#why-an-msi-and-what-it-did-and-did-not-solve), and an architecture that
gets half of what the other one gets reads to a user as an architecture where
the software does not really work. It is also the file
`crates/pl-update/src/flow.rs` hands over on Windows, so a zip-only ARM64
release would have to either keep declining to update or hand an installer-less
archive to a code path whose whole design is "return the path of a file for a
person to run".

**It is two downloads where macOS is one, and the argument against two downloads
was made in this file.** [macOS: one universal
binary](#macos-one-universal-binary) says two artifacts "doubles the choice the
user has to get right". That is still true and Windows pays it, because there is
no `lipo` for PE and building a second MSI is not optional once the first one
exists. Two things soften it, and neither is an excuse. Windows on ARM64
*emulates* x86-64, so an ARM64 machine that takes the x64 download runs it —
more slowly, and nobody here has measured how much more slowly, on either build.
And the mistake is asymmetric: `windows-x64` on an ARM64 machine works, while
`windows-arm64` on an x86-64 machine does not start at all.

**`pl update` and the artifact list are one change, not two.**
`crates/pl-update/src/flow.rs` maps a platform to `(label, extension)` through a
`#[cfg]` cascade with an explicit `None` fallback, and ARM64 landed in that
fallback: `pl update` **declined** rather than offering an ARM64 user an x86-64
`.msi`. That was correct, it failed closed, and it is the behaviour that a new
`#[cfg]` arm removes. The arm and the published file therefore have to arrive in
the same release — an arm naming a file no release carries converts a clean
refusal into a 404, which is a worse answer than "no update is available for
this platform" and is much harder to read from the user's end.

**The ARM64 download links the static C runtime, and this paragraph said it did
not until 2026-09-04.** `.cargo/config.toml` sets
`-C target-feature=+crt-static` under `[target.x86_64-pc-windows-msvc]` and,
since b092ee4 on 2026-08-15, under `[target.aarch64-pc-windows-msvc]` as well —
scoped per triple on purpose, and the note in that file explains why `[build]
rustflags` was wrong.

**The hole was real, and it stays written down.** From 546a288 (2026-08-15
00:33:44 +0300), which put `windows-11-arm` into `ci.yml` and `windows-arm64`
into `release.yml` and so built the first Windows-ARM64 binary this repository
ever produced, to b092ee4 (15:27:49 the same afternoon), this file named one
triple. Every ARM64 binary in v0.11.0 therefore links the *dynamic* C runtime
and imports `VCRUNTIME140.dll`, which is not part of Windows and arrives with
the Visual C++ redistributable, whose installer needs administrator rights —
the exact dependency that config file exists to remove, on behalf of the user
`docs/PLAN.md:120` describes as someone who cannot install software requiring
them. What was wrong here was the tense: this paragraph described that hole as
open for the twenty days after it was closed, in the document a releaser reads
while deciding whether a tree is fit to publish.

**Two checks stand behind the flag now, and the second is the one this file
omitted.** The byte scan is `tools/check-crt.ps1`, which reads the PE import
directories of the bytes that would actually ship: `tools/ci.ps1`'s step *no C
runtime redistributable is needed* calls it, and so does `ci.yml`'s step *No
ARM64 binary needs the VC++ redistributable* (`ci.yml:1066`), on the ARM64
`test` leg, over the staged `dist/`, on every push since v0.11.1. It can only
judge binaries that exist on the machine running it, which is exactly why no
gate leg could have caught v0.11.0. The check that needs no binaries at all is
`tools/ci.ps1`'s step *every Windows platform the release builds has a static
CRT declared* (`tools/ci.ps1:4228`): it reads the `windows-*` labels out of
`release.yml`'s matrix and the `[target.<triple>] rustflags` out of
`.cargo/config.toml`, and fails if a label's triple is missing or its flags do
not mention `crt-static`. It compares two text files, so it runs on every gate
leg — including the ones that could never build the artifact in question — and
it fails *before* a build rather than after one. `README.md` has documented it
since v0.11.1; this file had not.

One more thing guards the *fix* rather than the defect: `ci.yml`'s step
*RUSTFLAGS is not silently discarding .cargo/config.toml*, because cargo
replaces target rustflags with the environment variable rather than merging
them. **Corrected 2026-09-04:** this used to read "the moment such a block
appears while that job still sets `RUSTFLAGS`", and that premise is gone —
`ci.yml:564` now opens the `test` job with "THIS JOB SETS NO `RUSTFLAGS`, and
that is the whole point of the change that removed it on 2026-08-15." The step
remains as the guard against it coming back.

**What `windows-arm64` is actually checked by.** This is the paragraph that
decides whether every other sentence about ARM64 in this repository is honest,
so it is a table of the two workflows rather than an adjective:

| | `windows-x64` | `windows-arm64` |
|---|---|---|
| Where it lives in `ci.yml` | the `gate` job | the `test` job |
| On every push and pull request | `cargo fmt`, `cargo clippy`, and the whole of `tools/ci.ps1` — 78 steps, with a ledger and the skip discipline `-ExpectedSkips` enforces | `cargo fmt`, `cargo clippy --locked`, `cargo test --workspace --lib --bins --locked`, `cargo build --workspace --release --locked`, and the integration suites of `pl-fileio`, `pl-features`, `pl-draw`, `pl-design`, `pl-mutate`, `pl-update` and `pl` |
| `tools/ci.ps1` | yes | **never, on any trigger** |
| A ledger, and `reconcile` comparing it to the other legs | yes | **no ledger exists for this platform** |
| The PE icon and version resources, the 8.3 alias case | on every push | **nowhere** |
| The C-runtime import scan (`tools/check-crt.ps1`) | on every push, in the gate | on every push, in the `test` job — since v0.11.1, and it found nothing before because it could not run here |
| The differential oracles — Biopython, pydna, SciPy, resvg, Pillow, fontTools, the SEGUID reference | in the gate on every push | **nowhere** (`oracles` is `ubuntu-latest` and always was, so this is one platform's claim rather than a per-architecture one) |
| `tools/release.ps1` → `tools/check-archive.ps1` | on every push, in the gate | on every push, in the `test` job |
| `tools/build-msi.ps1` → `tools/check-msi.ps1`, per-user and per-machine | on every push, in the gate | on every push, in the `test` job |
| Has been run by a human being | yes, daily | **never** |

**The two packaging rows read `only in release.yml` until 2026-08-15, and that
was wrong on the day it was written.** The steps that pack the ARM64 zip, check
it from the outside, build the MSI and install, assert and uninstall it are
`ci.yml`'s *Package this platform, and check the archive from the outside* and
*Build the MSI, install it, check it, uninstall it*; both are guarded by
`runner.os == 'Windows'` and by nothing else, and `windows-11-arm` is in the
`test` job's matrix, so both run on every push and every pull request. They and
this table landed in the same commit and disagreed from birth — the steps were
added late and the table was not re-read. The error ran the safe direction, in
that the platform was better checked than the documentation claimed, but a table
whose stated purpose is deciding whether the other ARM64 sentences are honest
does not get to be wrong in either direction. `workflow_dispatch` on
`release.yml` remains the way to rehearse a full release without spending a tag.
The last row is the one no amount of CI moves: nobody has launched `polylinker.exe` on Windows ARM64, run `pl` there,
or double-clicked the `.msi`. That is not an ARM64 peculiarity — until 2026-09-03
*no* CI job on *any* platform opened the editor's window, and since then only the
`gui-smoke` job and the `.dmg` check do, on `ubuntu-latest` under Xvfb and on
`macos-latest` (green since run 33763643129), never on Windows — but on the
other three platforms the maintainer's own machine stands behind that gap, and
on this one nothing does.

**The ARM64 archive is allowed to ship without the Python extension module, and
if it does, it says so.** `crates/pl-py` links against CPython through pyo3, and
Windows resolves an extension module's symbols at link time, so an ARM64
`polylinker.pyd` needs an ARM64 CPython on the runner to link against — abi3
does not remove that requirement the way it does on Unix, which is why the macOS
cross-slice needs no interpreter and this does. Whether GitHub's
`windows-11-arm` image carries one was not established, and could not be from
here. So `tools/release.ps1` has an `-OmitPythonModule` switch that is refused
on every label but `windows-arm64`, refused unless its reason names that label,
and refused outright if a `.pyd` was in fact built; it writes an `omitted:` line
into `SHA256SUMS.txt`, and `tools/check-archive.ps1` accepts a missing
`polylinker.pyd` **only** on `windows-arm64` and **only** against that declared
line, printing the waiver whether the archive passes or fails. The user-visible
consequence is the one to state plainly: **an ARM64 download may contain
`pl`, `polylinker` and `pl-mcp` but no Python module**, and the manifest inside
it is where that is written down.

**One file is shared between the two Windows archives.**
`tools/check-archive.ps1` picks its required-file set by matching the archive
*name* against `windows`, which both labels do, so the ARM64 zip is held to the
full Windows list — the executables, the licence texts,
`Install-Polylinker.ps1`, `Install.cmd`, `polylinker.ico` and
`README-WINDOWS.txt`. That last one is a single file shipped inside both, so
nothing in it may name one architecture's download: a line telling an ARM64
reader to `Get-FileHash` `polylinker-<version>-windows-x64.zip` is telling them
to check a file they do not have.

**The architecture is never typed into the workflow.** `./tools/build-msi.ps1
-Dist dist -Out msi` is byte-identical on both Windows legs; the script reads
the `platform:` line out of `dist/SHA256SUMS.txt` — the same manifest it already
takes its whole file list from — and derives both the WiX `-arch` value and the
output file name from it. An `-arch` argument in YAML would have been a second
copy of a fact in a language the local gate cannot run, which is the mistake
`release.yml`'s header exists to refuse. Three checks stand behind that, and
each of them can fail. `build-msi.ps1` reads the finished package's `Template`
summary property back and refuses to leave a package whose `-arch` did not
reach WiX — and refuses just as loudly when it can find no Template value at
all, or more than one candidate, because "read nothing" and "read something
matching" are different results. `release.yml` then asks the same question a
second time from outside the script, through `WindowsInstaller.Installer`,
requiring `x64` or `Arm64` to match the leg's `matrix.label`; that second
reading is worth its lines because an ARM64 Windows will install an x64 package
under emulation, so `check-msi.ps1` on its own would pass a correctly-built
payload inside a mislabelled wrapper. And `tools/ci.ps1`'s step *the updater's
platform table and the release workflow agree, in both directions* compares
`PLATFORM_ARTIFACT`'s cascade against the build matrix, so an arm without a
matrix entry, or a matrix entry without an arm, is a red gate rather than a 404
on somebody's machine.

### Linux: which machines this actually runs on

The Linux artifacts are compiled inside an `almalinux:8` container, whose glibc
is **2.28**. glibc is backward but not forward compatible, so that is a floor
and not a preference:

| | glibc | Runs |
|---|---|---|
| RHEL/Rocky/Alma 8+, Ubuntu 20.04+, Debian 10+, Fedora 29+ | ≥ 2.28 | yes |
| Ubuntu 18.04 | 2.27 | **no** |
| RHEL 7 / CentOS 7 | 2.17 | **no** |

**Every row of this table said `no` except the first until 2026-09-03**, when
the floor was 2.39 and the three that failed were Ubuntu 22.04, Debian 12 and
RHEL 9 / Rocky 9 — the locked-down university PC and the cluster head node the
whole project is aimed at. The floor is a property of the machine that
compiled the binary, and this leg compiled on `ubuntu-latest`, which had become
24.04.

The failure is a bare ``version `GLIBC_2.28' not found`` at exec time, which
tells a wet-lab user nothing. So it is stated in three places, and one of them
is inside the archive: `README-LINUX.txt` travels with the binaries, because a
release page gets read once and a tarball gets copied onto a cluster by somebody
who never saw it.

**And it is measured rather than asserted.** The Linux job reads the highest
`GLIBC_x.y` symbol version the four artifacts actually reference, compares it
with the number written in `README-LINUX.txt`, and fails the release if the two
disagree. A runner image upgrade raises that floor silently; this turns it into
a red build instead of a bug report from somebody with an older cluster.

**In BOTH directions, since 2026-09-03.** It compared one way until then — it
failed when the binaries needed MORE than the file promised, and said nothing
when they needed less. That second case is not harmless: it is the file turning
away every user between the real floor and the claimed one. It is also exactly
what this change produced, and the check is what caught it: the artifacts
dropped to 2.28 while `README-LINUX.txt` still said 2.39, and the release went
red with the sentence *"these binaries only need glibc 2.28, and
README-LINUX.txt claims 2.39 — so the file turns away every user between the
two"*.

**Widening the floor means building against an older glibc, and the lever is
now a container rather than `runs-on`.** This paragraph named an older runner
image as "the only lever" until 2026-09-03. That lever is being taken away:
[actions/runner-images #14254](https://github.com/actions/runner-images/issues/14254)
begins deprecating the Ubuntu 22 images on 2026-09-17, with brownouts that
deliberately fail jobs, and removes them on 2027-04-17 — so pinning
`ubuntu-22.04` would have bought a few weeks and then failed releases at
random. The Linux leg instead runs `cargo build --release --workspace --locked`
inside an `almalinux:8` container, which is glibc 2.28 and supported to 2029,
and then packages on the host with `-SkipBuild -BinDir target/release` exactly
as the macOS leg does after `lipo`. A container is not subject to a runner
label's retirement, and the build command is the one in `tools/release.ps1`
rather than a second one that could drift from it.

That build is also the measurement that settles the GTK question below: the
container installs `libxkbcommon-devel` and `wayland-devel` and no GTK at all,
and the workspace builds.

**The container also needs `git`, and not having it cost fifteen releases.**
`bins/pl/build.rs` and `bins/pl-gui/build.rs` stamp `PL_COMMIT` by shelling out
to `git rev-parse --short=12 HEAD`, and both fall back to `unknown` rather than
failing, because a source tarball has no `.git` and a build that refused one
would be unpackageable by exactly the people most likely to package it. The
`almalinux:8` base image carries no `git`, so in here that fallback was firing on
a *release*: every Linux archive from v0.13.1 through v0.20.0 — fifteen tags, the
whole life of the container — shipped a `pl` that answered

```
pl 0.20.0 (unknown)
```

beside a `SHA256SUMS.txt` recording
`commit: 4cbd7103515c2833123c58705e02ae943e40e330` — the same fact, read twice
into one archive, disagreeing. macos-universal and both Windows legs compile on
the runner itself, where `git` is present, and were stamped correctly
throughout; that asymmetry is why reading one archive did not find it, and why
the fix was measured on all three before being written.

The range is measured and not inferred, at both ends: v0.13.0 is the last Linux
release built on the runner and its `pl` carries `05789f372dae`; v0.13.1 is the
first built in the container and its `pl` carries no commit at all. Nothing else
about the stamp changed between those two tags.

Two lines, because either alone stays silent: `git` in the `dnf` list, and
`git config --global --add safe.directory /w`, since the container runs as root
over a bind mount and git would otherwise refuse a `.git` owned by the runner's
uid as dubious ownership. The step then runs `git rev-parse --short=12 HEAD`
under `bash -eux`, so the stamp it is about to bake appears in the log and a
regression fails the step instead of being discovered in a download.

**And it cannot go quiet again.** `tools/release.ps1` refuses to package a `pl`
or `polylinker` whose bytes do not contain the commit its own manifest is about
to record. It is a byte search rather than `pl --version`, for the same reason
the architecture check reads PE and ELF headers rather than executing anything:
an archive built for another architecture must still be checkable on the machine
that packaged it. Run against the real v0.20.0 artifacts, that check throws on
`linux-x64` and passes on `macos-universal` and `windows-x64`.

**Run-time libraries.** `pl` and `pl-mcp` need nothing but libc. The GUI reaches
X11, xkbcommon, Wayland and EGL/GL through `dlopen` rather than linking them, so
they do not appear in `DT_NEEDED` and a missing one shows up as a failure to
start. `README-LINUX.txt` lists them, with the Debian/Ubuntu package names.
Notably **not** GTK: there is no gtk crate anywhere in `Cargo.lock`, and `rfd`'s
Linux path is the XDG portal over Wayland. (`libgtk-3-dev` sat in the
apt-install line of both workflows until 2026-09-03, on the strength of that
read of `Cargo.lock` alone. It is now measured rather than reasoned: the
release leg's `almalinux:8` container installs `libxkbcommon-devel` and
`wayland-devel` and no GTK at all, and the workspace builds. It is gone from
`ci.yml`'s three apt lines, and the release leg has no apt line left to remove
it from — nothing builds on that host any more.)

### Archive formats

`.zip` for Windows, `.tar.gz` for both Unixes — the convention, and on the Unix
side also the only one of the two that works. A zip has no portable place to
record a file mode, so `unzip` clears the executable bit and the first thing the
user does is `chmod +x`; a tar carries the mode in its header. Windows keeps the
zip because Explorer opens one with nothing installed and does not open a
`.tar.gz` at all.

Both are written by hand in `release.ps1` — entries sorted, timestamps pinned to
2000-01-01, uid/gid zero and no `uname`/`gname`, compression fixed — so the
archive is a function of its contents rather than of the day and the machine it
was built on. `Compress-Archive` cannot do the first two, and shelling out to
`tar` would additionally stamp the build account into every header.

### What is checked, and where

Everything in the left column that says `tools/ci.ps1` runs on every push and
every pull request, in the `gate` job of `.github/workflows/ci.yml`, as well as
on whatever machine you run the gate on. It used to say "locally" on two of
these rows, and that was the whole of the truth: nothing ran the file.

| Check | Where |
|---|---|
| `release.ps1` runs; its manifest is set-equal to `dist/` | `tools/ci.ps1` |
| ≥ 21 files hashed on Windows and ≥ 18 elsewhere, ≥ 8 font licence texts under `licences/`, `NOTICE.txt` / `LICENSE.txt` / `LICENSE-MIT.txt` / `features/NOTICE.txt` by name | `tools/ci.ps1` |
| The zip is a deterministic function of `dist/` | `tools/ci.ps1` |
| The **archive** verifies against its own `SHA256SUMS.txt`, licence set included | `tools/check-archive.ps1`, in the gate and on all four release runners |
| The **`.dmg`** attaches; its root is `Polylinker.app` and an `Applications` link; the bundle's `Info.plist` parses, names the permanent bundle identifier, the icon that is in `Resources/`, and the version the `pl` inside reports; every manifest member is inside with its recorded hash and nothing else is; every Mach-O carries the slices the `platform:` label claims; it detaches | `tools/check-dmg.sh`, in `release.yml`'s macOS job and, with `--launch`, on the macOS leg of `ci.yml`'s `test` job on every push |
| The tar writer produces something GNU tar or bsdtar will read | `tools/ci.ps1` (forces `-ArchiveFormat tar.gz` on Windows) |
| `release.yml` parses, carries exactly the four expected runners and the four expected platform labels, publishes only on a tag | `tools/ci.ps1` (PyYAML) |
| `release.yml` packs no archive of its own, and every `tools/` path it names exists | `tools/ci.ps1` |
| The release notes still carry the quarantine remedy, SmartScreen, the glibc floor, and the checksum caveat — and still contain no "Run anyway" | `tools/ci.ps1` |
| The measured glibc floor matches `README-LINUX.txt` | `release.yml`, Linux job |
| The updater's platform table and the release matrix name the same four artifacts, in both directions | `tools/ci.ps1` |
| The `.msi` is named for its leg's label, and its `Template` summary property says the same architecture | `release.yml`, both Windows jobs |
| A missing `polylinker.pyd` is accepted only on `windows-arm64`, only against a declared `omitted:` line, and is printed either way | `tools/check-archive.ps1` |
| **Not one `tools/ci.ps1` row above runs on `windows-arm64`** — that leg is in `test`, not `gate`; what it does run, and when the packaging rows reach it, is [Windows on ARM64](#windows-on-arm64) | nothing |

The tar writer is forced on Windows for a specific reason: it is Unix-only code,
and the Windows leg would otherwise never exercise it. That leg is the one that
runs on the author's machine, where an archive format's output can actually be
looked at, and a format whose only exercise is a green job on a runner is a
format nobody has read the output of. Since 2026-08-10 the Linux and macOS legs
of the `gate` job produce a `tar.gz` for real, where forcing the format is a
no-op and the step checks what a user will download.

## The Windows install path

`tools/release.ps1` produces `dist/polylinker-<version>-windows-x64.zip`, and on
the ARM64 runner the same script produces
`dist/polylinker-<version>-windows-arm64.zip` from the same code path — the
label is derived from the machine, not passed in. One of those two zips is the
download; everything in this section is true of both, and where it names a file
by its x86-64 name that is the older of the two and not the only one. Inside
either zip, beside the binaries and the licence texts, are three files:

| File | What it is |
|---|---|
| `Install-Polylinker.ps1` | the installer, in plain text |
| `Install.cmd` | four lines, so double-clicking works |
| `README-WINDOWS.txt` | verify, read, unblock, install — in that order |

### Why an MSI, and what it did and did not solve

**This section argued the opposite until 2026-08-05, when the decision was
reversed.** It is rewritten rather than deleted, because three of its four
arguments were answered by the design and one was not, and a reader deciding
whether to trust the installer deserves to know which is which.

An MSI now ships: `polylinker-<version>-windows-x64.msi`, and since 2026-08-14
`polylinker-<version>-windows-arm64.msi` beside it, both built by
`tools/build-msi.ps1` from `tools/installer/Polylinker.wxs`. The zip and the
readable PowerShell installer still ship alongside each of them. Everything
below about *why* an MSI is true of both; how much is known about the ARM64 one
in particular is [Windows on ARM64](#windows-on-arm64), and it is less.

**Answered structurally — the second file list.** The strongest objection was
that every compiled installer carries a second list of files, a WiX
`<Component>` set, hand-copied from `release.ps1`'s `$notices` array — and that
this copy had already drifted twice in one week, dropping a licence text each
time. `Polylinker.wxs` therefore contains no files at all. The component set is
**generated** from `dist/SHA256SUMS.txt`, the same manifest `check-archive.ps1`
verifies, and the gate step *the MSI is generated from the manifest and not from
a second file list* asserts the two are equal — including a negative control, so
the comparison is known to be able to notice a difference rather than assumed to
be. There is still exactly one file list; the MSI is a second reader of it, not
a second copy of it.

**Answered by where it runs — nothing installed on the build machine.** WiX is a
`dotnet tool` and there is no .NET SDK on the author's machine. It is therefore
a *CI-time* dependency only: *one* MSI step in `tools/ci.ps1` — *the MSI
installs, does what it says, uninstalls, and leaves nothing* — is preconditioned
on `wix`, so a contributor without an SDK still runs every other step. (That
last clause used to carry the count of those other steps. It is relative now on
purpose: the count is a property of `tools/ci.ps1`, the README states it and a
test recomputes it from the file on every run, and a second hand-written copy
down here was one more number waiting to go stale — which is the exact failure
the README's paragraph about its own counts exists to describe. The other two
MSI steps do not need `wix`. *The MSI is generated from the manifest and not
from a second file list* calls `build-msi.ps1 -GenerateOnly`, which returns
before the `wix` lookup, and is preconditioned on `dist/SHA256SUMS.txt` alone;
*the MSI takes no file type away from a program the reader already uses* reads
`Polylinker.wxs` and has no precondition at all, so it runs on every leg of the
gate.) `cargo build` and `cargo test` acquired no dependency at all.

That leniency used to mean the install test ran nowhere. `wix` was absent on the
one machine running the gate, and no machine ran the gate, so *the MSI installs,
does what it says, uninstalls, and leaves nothing* — the only check that puts an
actual `msiexec` against an actual registry — was skipped for six releases and
the MSI's real oracle was `release.yml`, after the tag. The `gate` job's Windows
leg installs WiX 5.0.2 and the UI extension and assembles a `dist/` for it to
read; without them the step's precondition returns `$false`, which is a skip
with no declared reason, and under `-ExpectedSkips` that fails. So it now runs
on every push or the build is red. (On the Linux and macOS legs it declares
`not windows` — there is no `msiexec` to drive — and that string is checked
against `$IsWindows` rather than believed.)

**Answered by writing it in the gate's own language.** `tools/check-msi.ps1` is
PowerShell, like the rest of the gate. It installs with `msiexec`, asserts
against the disk and the registry, uninstalls, and asserts nothing survived —
including that a *planted* default handler for `.dna` is still intact, which is
what turns "the associations are additive" from a hope into a measurement.

**Not answered, and not going to be — signing.** Everything below is still true,
and it is the permanent state rather than an interval: there is no certificate
and none is planned. The MSI ships anyway, because the standard Windows install
experience was judged worth the cost. Two things reduce the damage: the MSI
installs **for the current user by default**, which raises no elevation prompt
at all and so never shows the `Publisher: Unknown` consent dialog; and the zip
remains, for anyone whose policy refuses unsigned packages or who would simply
rather read a script.

Because there is no certificate, and every argument for a compiled installer
quietly assumes one.

With a signature an MSI is clearly right: Group Policy and Intune consume it, an
administrator gets a product code instead of a detection script, and the "one
person tries it, then asks IT for ten machines" path has a real second half.
**Without a signature that second half does not exist.** An unsigned per-machine
MSI hands the departmental administrator the yellow-banded UAC consent dialog
reading `Publisher: Unknown` — the most alarming thing Windows shows — and lands
in exactly the environments most likely to run an AppLocker or WDAC policy that
refuses unsigned packages outright. The format aimed at IT is the format IT's
policy blocks.

So the question is what to ship without one, and it follows from what an
unsigned artifact can still offer. Unsigned-and-opaque is the worst of the
options: an Inno or NSIS stub asks the user to execute several megabytes they
cannot inspect, from a publisher Windows says is unknown, and the only
affordance it offers is the click-through that this document already calls
teaching a bad habit. Unsigned-and-readable is defensible: a zip whose contents
can be listed before anything runs, a checksum that can be checked before
anything is extracted, and an installer that is text.

Readability is the only trust affordance left once the cryptographic one is
ruled out, and a compiled installer is precisely the choice that discards it.

Three supporting reasons, which stand on their own and would still stand if the
first one were ever reversed:

1. **The licences travel structurally rather than diligently.** Every compiled
   installer has a second file list — a WiX `<Component>` set, an Inno `[Files]`
   section — that is a hand-maintained copy of `release.ps1`'s `$notices` array.
   The comments in that array are a thirty-line record of exactly that copy
   drifting, twice, on 2026-08-03 and 2026-08-04. The zip has no file list: it
   *is* `dist/`. The obligation becomes impossible to drop rather than
   remembered.
2. **Nothing has to be installed on the build machine.** WiX v6 is a `dotnet
   tool` and there is no .NET SDK here, so it is two network installs; WiX v3 is
   a frozen 30 MB toolchain; Inno is another install; MSIX has its compiler
   already (`makeappx`) and cannot ship unsigned at all. Zip plus PowerShell
   costs nothing.
3. **PowerShell is the language the gate is already written in.** `tools/ci.ps1`
   can exercise the installer in its own language, against a scratch registry
   root and a temp prefix — and it does. An Inno `[Code]` section would be a
   third language the gate cannot reach, holding the PATH and registry surgery
   whose bugs are the destructive kind.

**Nothing on this list is outstanding.** Signing was the last item on it and is
withdrawn rather than pending: the MSI, the three binaries and the zip all ship
unsigned and go on doing so. The MSI itself arrived on 2026-08-05, and the
`-AllUsers` layout below did turn out to be the layout it uses, so it was a port
and not a redesign.

One thing the port deliberately did **not** carry across. The PowerShell
installer takes the *default* handler for `.plproj` (`Install-Polylinker.ps1`,
the association table). The MSI does not associate `.plproj` at all, because
double-clicking one cannot work: the GUI decides a file's format by content
through `pl_fileio`, and no crate under `crates/` knows the `.plproj` format —
it is a bench file read by `bins/pl-gui/src/session.rs` from a menu. A
double-click reaches `load()` → `load_as()` and fails. The gate step *the MSI
takes no file type away from a program the reader already uses* asserts the
association stays absent.

### What it does

Per-user by default. No elevation, no UAC prompt at any point.

| | Per-user (default) | `-AllUsers` |
|---|---|---|
| Program files | `%LOCALAPPDATA%\Programs\Polylinker` | `C:\Program Files\Polylinker` |
| Start Menu | one `Polylinker.lnk`, no folder | same, in the common menu |
| Uninstall entry | `HKCU\...\Uninstall\Polylinker` | `HKLM\...` |
| PATH (`-AddToPath`) | `HKCU\Environment` | machine environment |
| File associations | opt-in, per-user | **refused** |
| Needs elevation | no | yes, and it will not elevate itself |

The install directory is `%LOCALAPPDATA%\Programs\Polylinker` and deliberately
**not** `%LOCALAPPDATA%\Polylinker`. The latter is the app's own state root —
`recover.rs:243-256` and `pl-scan/src/store.rs:22-36` both land there — and
program files sharing a directory with user state is how an uninstaller ends up
unable to tell them apart.

`-Associate` is refused with `-AllUsers`, on purpose. A machine-wide install is
being run by an administrator on behalf of other people, and "ask, don't take"
cannot be satisfied by asking the wrong person.

Before anything happens the installer prints the complete plan — every file,
every registry value, every PATH change — and waits for a typed `yes`. `-DryRun`
prints the plan and stops.

### What it will not do

* **Contact the network.** Not to check a version, not for anything else. The
  gate greps the installer for `Invoke-WebRequest`, `Invoke-RestMethod`,
  `Start-BitsTransfer`, `System.Net`, `WebClient`, `HttpClient`, `curl.exe`,
  `schtasks`, `Register-ScheduledTask`, `New-Service`, `DownloadFile` and
  `DownloadString`, and fails if any of them appears. The section below is a
  decision; this makes it a fact.
* **Install an updater, a service or a scheduled task.**
* **Take a file association.** See below.
* **Put `pl.exe` on PATH** unless asked with `-AddToPath`.

### File associations

`docs/PLAN.md:222` — *ask, don't take*. It costs nothing to honour, because
since Windows 8 an installer cannot legitimately set a default anyway: the
default lives under `Explorer\FileExts\<ext>\UserChoice` behind a per-user hash
only the shell can compute.

So `-Associate` writes what Windows actually intends an application to write: a
ProgId under `Software\Classes`, referenced from the extension's
`OpenWithProgids` list, plus an `Applications\polylinker.exe` entry. Polylinker
appears in *Open with*; whatever was the default stays the default. The prompt
reads the current handler out of the registry and names it — *"SnapGene Viewer
will keep opening .dna files"* — which is true rather than a hedge.

`.plproj` is the one exception, and only because Polylinker defines that format.
Claiming the default for a file type you invented is not what PLAN.md forbids.

Reversible with `-Unassociate`, by the uninstaller, or by deleting one visible
HKCU subtree.

The app side already worked: `App::open_argv` (`bins/pl-gui/src/main.rs:2894`)
takes every argument as a path and says so in its own doc comment.

### Upgrade

Run it again. It reads `install-receipt.txt`, prints `old -> new`, refuses while
`polylinker.exe` or `pl.exe` is running (naming the process and PID, because
Windows will not replace a mapped file and a half-finished upgrade is worse than
a refusal), replaces the files, and leaves PATH, associations and all of
`%LOCALAPPDATA%\Polylinker` alone.

### Uninstall

Settings → Apps, or `Uninstall.cmd` in the install folder. It removes exactly
what `install-receipt.txt` records — the receipt is a transcript of the install,
not a second guess at it — and **keeps everything in `%LOCALAPPDATA%\Polylinker`**.

Four things live there with four different claims:

| | | Uninstall |
|---|---|---|
| `layout` | a window preference | kept |
| `recovery\*.recover` | **unsaved user work**, rescued from a crash | kept |
| `session-*` | the restore-tabs bench | kept |
| `index\` | a regenerable cache, possibly hundreds of MB | kept unless `-RemoveCache` |

`recover.rs:223-231` already documents `recovery\` as somewhere "a user can find
and delete them without touching anything else", which reads as an argument for
never touching it programmatically. There is deliberately no "also remove my
settings?" checkbox: a checkbox at uninstall time is answered by muscle memory,
and one of the two answers cannot be taken back.

`tools/ci.ps1` plants a sentinel `.recover` file, installs, uninstalls, and
fails if the sentinel is gone. That assertion is the only thing that makes this
a promise in fact rather than in prose.

### What a Windows user actually sees

Being asked to run a `.cmd` out of a zip you downloaded is, structurally, the
shape of a lure. `README-WINDOWS.txt` says so in those words rather than
pretending otherwise, and then says what is different: both files are short and
readable, `-DryRun` shows the whole plan, and nothing runs until the user types
`yes`.

The order in `README-WINDOWS.txt` is verify → read → unblock → install:

1. `Get-FileHash` the zip against the published sidecar.
2. Open `Install-Polylinker.ps1`, or run it with `-DryRun`.
3. `Unblock-File` the **archive**, before extracting. Clearing the mark on the
   zip means nothing extracted from it carries one, so there is no prompt at
   all — clearing it afterwards means doing it to every extracted file.
4. Run it.

On first launch of `polylinker.exe`, SmartScreen may show *"Windows protected
your PC"*. The words *"More info → Run anyway"* appear nowhere in anything
shipped, because instructing somebody to click past a security warning is the
habit this project does not want to teach. What the shipped text says instead is
what the warning means (Windows does not recognise the publisher; it has not
found anything wrong with the file), what the checksum does and does not prove
(that this copy matches the release page; nothing about who built it), that the
build is unsigned by decision and that no later release will be different, and
that some managed machines will refuse it outright and the right response there
is to ask the administrator rather than work around it.

That third item used to read "what a certificate costs", because
`README-WINDOWS.txt` used to carry the price. It does not any more — a price is
what you quote for something somebody might buy — and this sentence was
corrected on 2026-08-06 to describe the text that actually ships.

### Deploying to several machines

```powershell
# In an elevated session, on each machine:
.\Install-Polylinker.ps1 -AllUsers -Yes
```

`-Yes` skips the typed confirmation; `-DryRun` first is still the right way to
see what it will do. No associations are registered — each user runs
`-Associate` for themselves if they want it.

This is the case an MSI serves properly, and it is also the case where shipping
unsigned costs the most: the AppLocker or WDAC policy that refuses an unsigned
package is likeliest to be running on exactly these machines. The zip and the
readable script ship beside the MSI for that reason, and if the policy refuses
those too, the answer is the administrator rather than a workaround.

## macOS notarisation

**Not done, and not planned.** There is no Apple Developer Program membership
and no *Developer ID Application* certificate, so nothing that ships is signed
or notarised and Gatekeeper refuses a downloaded binary exactly as [What an
unsigned build costs the user](#what-an-unsigned-build-costs-the-user)
describes. The `xattr -d com.apple.quarantine` remedy in `README-MACOS.txt` and
in the release notes is permanent text and not a stopgap; it is worded as a
named command rather than a right-click for the reason given in that section.

It is also not automated, which is a second and independent reason. Notarisation
needs an Apple ID and an app-specific password, and a release script that can
hold those is a release script that can leak them — the same rule that keeps key
handling out of the Windows path. `release.ps1 -MacIdentity` prints a pointer to
this section and does nothing else.

The recipe below is recorded because `release.ps1` points at it and because
anyone who forks this and does hold a Developer ID will want it — not because it
is queued here. It runs on the universal binary after `lipo` and before
packaging:

```bash
for f in target/universal/pl target/universal/polylinker target/universal/pl-mcp; do
  codesign --force --options runtime --timestamp \
    --sign "Developer ID Application: NAME (TEAMID)" "$f"
done
ditto -c -k --keepParent target/universal dist/polylinker.zip
xcrun notarytool submit dist/polylinker.zip \
  --apple-id APPLE_ID --team-id TEAMID --password APP_SPECIFIC_PASSWORD --wait
xcrun stapler staple target/universal/polylinker
```

`--options runtime` is not optional: notarisation rejects a binary without the
hardened runtime, and the rejection message does not say so clearly.

`codesign` signs the individual Mach-O files; a stapled ticket attaches to a
bundle or a disk image, so notarisation of bare executables verifies online at
first launch rather than offline. For a tool whose pitch is that it needs no
network, that is the argument a signed Polylinker would face for building a
`.app` bundle and a `.dmg` as well.

**That paragraph ended "None of the three exist here ... what ships on macOS is
three bare executables in a tarball" until 2026-09-03.** Two of the three exist
now, for a reason that has nothing to do with signing: a bare executable on a
Mac opens a Terminal beside itself and shows its file name in the menu bar,
and a lab machine's user expects an icon they can drag to Applications.
`tools/build-dmg.sh` stages `Polylinker.app` from `dist/SHA256SUMS.txt` — the
same one file list the MSI is generated from, so the bundle has no file list
of its own — and `hdiutil` wraps it as `polylinker-<v>-macos-universal.dmg`
beside the tarball. The bundle carries an `Info.plist`, `Polylinker.icns`
(drawn from the same `polylinker.svg` as the Windows icon, by
`bins/pl-gui/icon/build-icns.py`, and pinned by sha256 in
`bins/pl-gui/src/main.rs` like the `.ico`) and every licence text under
`Contents/Resources`. It carries no `_CodeSignature` and no notarisation
ticket, so Gatekeeper refuses it exactly as it refuses the bare files, and
`README-MACOS.txt` and the release notes give the recursive form of the same
remedy. It registers no document types, and that is measured rather than tidy:
the editor takes files from argv and drag-and-drop, and neither winit 0.30 nor
eframe 0.38 delivers the Apple Event a Finder double-click on a document sends
(checked in their sources 2026-09-03 and re-checked at the egui 0.38 upgrade:
neither crate mentions `NSAppleEventManager`, `kAEOpenDocuments` or an
open-files handler anywhere), so claiming the eight extensions would
put Polylinker in every "Open With" menu and open it to an empty window — the
`.plproj` mistake, on every format at once. The tarball still ships, unchanged,
and is still what `pl update` fetches on macOS: a `.dmg` is neither an
installer to run nor an archive to unpack, and teaching the updater a third
kind is a separate change (`crates/pl-update/src/flow.rs` says so at the arm).
`hdiutil` writes timestamps into the filesystem it makes, so unlike the zip and
the tarball the image is not reproducible from `dist/`, and no gate step claims
it is. There is still no Homebrew formula.

## There is no auto-updater, on purpose

This was a decision, not an omission.

Polylinker's claim is that it runs offline and sends nothing about your work
anywhere. That is the claim as it stands after 2026-08-06, and the wording is
deliberate: it is not "sends nothing", because `pl update` sends a request. An
auto-updater contradicts it twice over: it phones a server on a schedule, which
is a beacon saying this machine exists and is running this version, and it
downloads and executes code the user did not ask for. On a lab machine that also
holds unpublished sequence, both are worth avoiding.

The update path is therefore: **the user checks when the user wants to.**
`pl --version` prints the version and the commit, and asks nobody anything. The
release page lists the current one.

Since 2026-08-06 there is also a way to have that comparison made for you, and
it is opt-in at every point: `pl update`, which is a verb somebody types, and a
switch in the desktop app that ships off. Neither is an auto-updater and neither
installs anything — see [What exists,
precisely](#what-exists-precisely) and [The decision to expose
it](#the-decision-to-expose-it). The four conditions below were written before
any of it existed, and are the reason it is shaped the way it is:

1. It downloads nothing without being asked, each time.
2. It verifies a signature over the download before the bytes touch disk in an
   executable location — a checksum fetched from the same server as the file
   proves nothing about an attacker who controls the server.
3. The public key is compiled into the binary being replaced, so the trust
   anchor is not fetched from the network.
4. It never replaces a running binary silently.

Any updater that cannot meet all four is worse than telling the user to
download the new version themselves.

The reason for building the material first is that it cannot be retrofitted.
Requirement 3 says the trust anchor is in *the binary being replaced*, so the
key has to be shipping in released binaries before any updater those binaries
grow can use it; an updater added first would have nothing to check against
except a key it downloaded, which is the failure requirement 2 names. Publishing
signatures now costs nothing and lets a user who wants to check one do so by
hand — the release notes give the command.

### What exists, precisely

As of 2026-08-06 `crates/pl-update` contains an implementation that meets all
four, and it now has two callers: the `pl update` verb, and an off-by-default
switch in the desktop app. The argument for wiring it in is in **[The decision
to expose it](#the-decision-to-expose-it)** below, which is the review this
section said would have to happen first.

*What is there.* `pl_update::check` makes one request, for the latest release's
manifest, and reads a version out of it. `pl_update::fetch_and_verify` fetches
`SHA256SUMS.txt` and `SHA256SUMS.txt.sig` **into memory**, verifies the Ed25519
signature against the compiled-in `RELEASE_PUBLIC_KEY`, and only then requests
the platform artifact at all; a failed signature means the artifact is never
asked for, nothing is written, and the error says the signature failed rather
than that the network did. The download lands on a `.part` file, is hashed with
SHA-256, and is renamed into place only if it matches the entry in the
*verified* manifest. There is no path on which a checksum alone is sufficient:
the manifest type has one constructor and it checks the signature first.

The four, mapped:

| # | How | Held by |
|---|---|---|
| 1 | Two functions, and they run when they are called. No thread, no timer, no clock, no stored "last checked" | `tests/handoff.rs` scans the sources for every one of those and fails if any appears |
| 2 | The signature is verified in memory before the artifact is requested | `the_artifact_is_never_even_requested_when_the_signature_fails` |
| 3 | `RELEASE_PUBLIC_KEY`, compiled in, reaching the verifier untouched | `the_verifier_is_handed_the_compiled_in_key_unaltered` |
| 4 | It replaces nothing. It returns the *path* of a verified file for a person to run, and refuses to write into the directory it is running from | `the_last_thing_this_crate_does_is_hand_over_a_path`, `the_destination_may_not_be_the_directory_this_binary_runs_from` |

It also refuses a release that is not **newer** than the running one, compared
numerically — `0.1.2` is not an upgrade from `0.1.10` — because an older
release is genuinely signed, and a rollback would otherwise verify perfectly.

*What is still not there.* No installer, no background service, no scheduled
task, no timer, and nothing that replaces a running binary. `pl-mcp` does not
depend on `pl-update` at all.

The decision at the top of this section is unchanged, and it is worth being
precise about what it was against: an **auto**-updater — one that phones home on
a schedule and installs what it finds. Nothing here does either. There is
nothing that could run unattended, and nothing that installs: the last thing the
crate does is name a file.

### The decision to expose it

**Decided 2026-08-06.** The crate is now reachable from two places, and from
nowhere else.

**`pl update`**, in `bins/pl`. `pl update --check` makes one request and reports;
`pl update` downloads, verifies, prints a path and stops. Requirement 1 is met in
its strongest available form — the request happens because somebody typed the
verb, and the process then exits. There is no stored state, no "last checked",
and no run of `pl` in which a request happens and the argv does not say so.

**A switch in the desktop app**, in `bins/pl-gui`, **shipped off**. Turned on, it
asks once per launch, on a worker thread, and shows a quiet notice with a button
to the release page. It never downloads.

Three things about that switch are the whole of why it was allowed to exist.

*It is off, and off is a promise and not a preference.* A new installation has no
layout file, so it gets `Layout::default()`, and `update_check` is `false` there.
A damaged or hand-edited file falls back to off — `settings.rs` reads this one
key as `== "1"` where `restore_tabs` reads `!= "0"`, because the failure to avoid
here is a machine that contacts a server because its settings file was truncated.
`a_first_run_contacts_nothing` and
`nothing_a_damaged_file_can_hold_switches_the_update_check_on` hold both.

*The consent is informed.* The sentence next to the checkbox says what the
request contains and what it does not — no sequence, no file name, no
identifier — and is displayed beside the switch rather than only on hover, so it
cannot be agreed to without being visible. `the_update_setting_says_what_it_sends`
fails if any clause of it is deleted.

*"Once per launch" is a latch, not an intention.* `maybe_start` is called from
the paint loop, which runs continuously, so anything short of a latch is a
request per frame. The latch is set the first time and never cleared: a failed
check is not retried, and unticking and reticking the box inside one run buys no
second request. There is no clock anywhere in it.

**Where the honest weakness is, stated rather than left to be found.**
Requirement 1 says "without being asked, *each time*". The CLI meets that
literally. The GUI switch does not: it is one act of consent that authorises one
request per launch until it is withdrawn, which is a persisted permission rather
than a fresh answer each time. That is a real difference and it is why the switch
is off by default, why the sentence beside it is worded as it is, why it is one
click to revoke, and why the app does not download. A per-launch prompt was
considered and rejected: a dialog on every start that most people learn to
dismiss is consent theatre, and it would train exactly the habit
`docs/RELEASING.md` refuses to teach elsewhere in this file. Anyone who wants
the per-invocation form has `pl update --check`.

**What holds the boundary.** Neither binary may reach the network from anywhere
else. `bins/pl`'s `only_the_update_verb_can_reach_the_network` reads
`src/main.rs` and fails if `pl_update` appears outside `cmd_update`;
`bins/pl-gui`'s `only_the_update_module_can_reach_the_network` reads every file
in `src/` and fails if it appears outside `update.rs`. Both were proven by
adding a network probe elsewhere and watching every *other* test stay green — a
file picker with a probe bolted onto it still picks files, which is why this
cannot be left to review. The GUI test additionally fails if `update.rs` ever
gains `fetch_and_verify`, because a downloader in the app is the first half of
the installer requirement 4 forbids.

The installer inherits this rule and the gate enforces it: `tools/ci.ps1` fails
if any network or scheduling facility appears anywhere in `tools/installer/`.

Note that `docs/PLAN.md` §5.1 still describes a Tauri stack with a "free,
signature-mandatory auto-updater", and that §10 risk 10's `bundle > windows >
signCommand` and the roadmap row at PLAN.md:224 — both written against it — were
struck through there on 2026-08-06, and the ADR-1 heading, the v0.1 roadmap
row, the `npm run dev` hard rule, risk 7, §12 steps 28–30 and the ADR-1 and
ADR-3 rows of Appendix B on 2026-09-03 — with the §5.2 tree annotated in place
and the §5.6 table left as written under a dated note, since neither takes a
strikethrough usefully. (*This
said "risk 9" from 2026-08-06 to 2026-09-03; `signCommand` is under risk 10,
"Windows code-signing eligibility".*) **The app is not Tauri** — it is
eframe/egui with no webview (`bins/pl-gui/Cargo.toml`). This
document supersedes the updater half of that plan. The paragraphs are left in
place because PLAN.md is a record of how the architecture was decided, not a
description of what is built, but nobody should read them as a live intention.

## Reproducibility

`SHA256SUMS.txt` records the commit and the exact `rustc` version, and the
script warns when the working tree is dirty, because a hash that cannot be tied
to a commit is a number and not a guarantee. Byte-for-byte reproducible builds
across machines are **not** claimed: the build embeds absolute paths, and
verifying the claim needs a second machine to build on. Saying so is better than
implying a property nobody has checked.
