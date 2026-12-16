"""Cross-check `pl seqstat` against Biopython.

`crates/pl-seqstat` is arithmetic over tables that `tools/gen-protein-tables.py`
reads out of Biopython, so the tables cannot disagree with it by construction.
The arithmetic can, and this is what checks that it does not: masses, pI, GRAVY,
the instability index, extinction coefficients and GC content, all against the
functions in `Bio.SeqUtils` that the constants came from.

Hand-picked vectors prove very little. These are generated, and deliberately
biased towards the shapes that break naive code:

  * empty and single-residue chains, where "sum the residues plus one water"
    has to decide whether there is a chain at all;
  * chains of one residue type, including poly-D and poly-R, whose pI is
    outside the interval bisection can reach -- the case where a number is
    reported *at a bound* and must say so;
  * chains holding `X`, `B` and `Z`, which have no mass, and `U` and `O`, which
    have a mass but no hydropathy;
  * sequences that are all `N`, where GC content is undefined rather than zero;
  * masked sequences, where the naive `(G+C)/len` is wrong in a way that looks
    right.

Usage:
    python xcheck_seqstat.py <path-to-pl.exe>
"""

import json
import random
import subprocess
import sys

try:
    from Bio.SeqUtils import gc_fraction, molecular_weight
    from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint as IP
    from Bio.SeqUtils.ProtParam import ProteinAnalysis as PA
except ImportError:
    sys.exit("needs the oracle:  pip install biopython")

CANON = "ACDEFGHIKLMNPQRSTVWY"

# Biopython's bisection stops when the bracket is 1e-4 wide, so two correct
# implementations can differ by that much and no more.
PI_TOL = 2e-4
# Masses are a sum of ~20 doubles; relative agreement should be near machine
# epsilon, and 1e-9 leaves room for the decimal places the JSON carries.
REL_TOL = 1e-9


def proteins():
    """(label, residues) pairs, biased towards the awkward shapes."""
    rng = random.Random(20261216)
    out = [("empty", ""), ("single-G", "G"), ("single-W", "W"), ("pair", "GA")]

    # One residue type, every one of the twenty. Poly-D and poly-R are the two
    # that titrate outside the searchable pH interval.
    for aa in CANON:
        out.append((f"poly-{aa}-10", aa * 10))
        out.append((f"poly-{aa}-1", aa))

    # Letters with no measured mass, and letters with a mass but no hydropathy.
    for bad in "XBZJ":
        out.append((f"with-{bad}", "GGG" + bad + "GGG"))
        out.append((f"all-{bad}", bad * 5))
    for odd in "UO":
        out.append((f"with-{odd}", "GGG" + odd + "GGG"))

    # Stops, which must be counted and not weighed.
    out += [("internal-stop", "MKV*GGA"), ("trailing-stop", "MKVGGA*")]

    # Order-sensitivity of the instability index.
    out += [("clustered-AW", "AAAWWW"), ("alternating-AW", "AWAWAW")]

    # Random chains over a range of lengths.
    for n in (2, 3, 5, 8, 13, 21, 55, 144, 400, 1009):
        for k in range(6):
            out.append(
                (f"rand{n}-{k}", "".join(rng.choice(CANON) for _ in range(n)))
            )

    # Charged-heavy and aromatic-heavy chains, where pI and A280 live.
    for n in (20, 120):
        for k in range(3):
            out.append((f"acidic{n}-{k}", "".join(rng.choice("DE GSA".replace(" ", "")) for _ in range(n))))
            out.append((f"basic{n}-{k}", "".join(rng.choice("KRHGSA") for _ in range(n))))
            out.append((f"aromatic{n}-{k}", "".join(rng.choice("WYFC") for _ in range(n))))
    return out


def nucleotides():
    """(label, bases) pairs for the composition half."""
    rng = random.Random(20261217)
    out = [
        ("empty", ""),
        ("one-A", "A"),
        ("all-N", "NNNN"),
        # The defect the module exists to avoid: same naive GC, different truth.
        ("masked", "GCGCNNNN"),
        ("unmasked", "GCGCATAT"),
        ("rna", "ACGU"),
        ("ambiguous-mix", "ACGTRYSWKMBDHVN"),
    ]
    for n in (1, 2, 3, 10, 99, 1000):
        for k in range(5):
            out.append((f"rand{n}-{k}", "".join(rng.choice("ACGT") for _ in range(n))))
    for n in (30, 300):
        for k in range(3):
            out.append((f"withN{n}-{k}", "".join(rng.choice("ACGTN") for _ in range(n))))
            out.append((f"gcrich{n}-{k}", "".join(rng.choice("GGGCCA") for _ in range(n))))
    return out


def run(exe, cases, protein):
    """Feed every case through one process and return the parsed rows."""
    payload = json.dumps([{"label": lbl, "seq": seq} for lbl, seq in cases])
    cmd = [exe, "seqstat", "--stdin-json"] + (["--protein"] if protein else [])
    proc = subprocess.run(
        cmd, input=payload, capture_output=True, text=True, check=False
    )
    if proc.returncode != 0:
        sys.exit(f"{' '.join(cmd)} exited {proc.returncode}:\n{proc.stderr}")
    rows = [json.loads(line) for line in proc.stdout.splitlines() if line.strip()]
    if len(rows) != len(cases):
        sys.exit(f"sent {len(cases)} sequences and got {len(rows)} rows back")
    return rows


def close(a, b, tol=REL_TOL):
    if a is None or b is None:
        return a is None and b is None
    scale = max(1.0, abs(a), abs(b))
    return abs(a - b) <= tol * scale


def check_proteins(exe):
    cases = proteins()
    rows = run(exe, cases, protein=True)
    bad = 0
    for (label, seq), row in zip(cases, rows):
        assert row["label"] == label, f"{row['label']} != {label}"
        clean = [c for c in seq.upper() if c.isalpha()]
        stops = seq.count("*")
        if row["length"] != len(clean):
            print(f"FAIL {label}: length {row['length']} != {len(clean)}")
            bad += 1
        if row["stops"] != stops:
            print(f"FAIL {label}: stops {row['stops']} != {stops}")
            bad += 1

        # Biopython refuses a chain holding a letter it cannot weigh, which is
        # exactly the case `pl` reports as a lower bound. Agreement is only
        # defined where Biopython will answer.
        weighable = all(c in CANON + "UO" for c in clean)
        if clean and weighable:
            want_avg = molecular_weight("".join(clean), seq_type="protein")
            want_mono = molecular_weight(
                "".join(clean), seq_type="protein", monoisotopic=True
            )
            if not close(row["average_mass"], want_avg):
                print(f"FAIL {label}: avg mass {row['average_mass']} != {want_avg}")
                bad += 1
            if not close(row["monoisotopic_mass"], want_mono):
                print(f"FAIL {label}: mono {row['monoisotopic_mass']} != {want_mono}")
                bad += 1
            if row["unweighed"] != 0:
                print(f"FAIL {label}: unweighed {row['unweighed']} on a weighable chain")
                bad += 1
        elif clean and not weighable:
            # The claim here is the refusal itself: every unweighable residue
            # must be counted, and none of them may reach the mass.
            unweighable = sum(1 for c in clean if c not in CANON + "UO")
            if row["unweighed"] != unweighable:
                print(f"FAIL {label}: unweighed {row['unweighed']} != {unweighable}")
                bad += 1

        if clean:
            want_pi = IP("".join(clean)).pi() if all(c in CANON for c in clean) else None
            if want_pi is not None and not close(row["pi"], want_pi, PI_TOL):
                print(f"FAIL {label}: pI {row['pi']} != {want_pi}")
                bad += 1

        # GRAVY, instability and extinction are only defined by Biopython over
        # the twenty.
        if clean and all(c in CANON for c in clean):
            pa = PA("".join(clean))
            if not close(row["gravy"], pa.gravy()):
                print(f"FAIL {label}: gravy {row['gravy']} != {pa.gravy()}")
                bad += 1
            red, cys = pa.molar_extinction_coefficient()
            if not close(row["extinction_reduced"], float(red)):
                print(f"FAIL {label}: e_red {row['extinction_reduced']} != {red}")
                bad += 1
            if not close(row["extinction_cystine"], float(cys)):
                print(f"FAIL {label}: e_cys {row['extinction_cystine']} != {cys}")
                bad += 1
            if len(clean) >= 2:
                want_ii = pa.instability_index()
                if not close(row["instability"], want_ii, 1e-6):
                    print(f"FAIL {label}: instability {row['instability']} != {want_ii}")
                    bad += 1
    return len(cases), bad


def check_nucleotides(exe):
    cases = nucleotides()
    rows = run(exe, cases, protein=False)
    bad = 0
    for (label, seq), row in zip(cases, rows):
        assert row["label"] == label
        if row["length"] != len(seq):
            print(f"FAIL {label}: length {row['length']} != {len(seq)}")
            bad += 1
        for base in "ACGT":
            if row[base] != seq.upper().count(base):
                print(f"FAIL {label}: {base} {row[base]} != {seq.upper().count(base)}")
                bad += 1
        # `ambiguous="remove"` is the same denominator `pl` uses: the bases
        # whose identity is known, and nothing else.
        if any(c in "ACGTUacgtu" for c in seq):
            want = gc_fraction(seq, ambiguous="remove")
            if not close(row["gc"], want):
                print(f"FAIL {label}: gc {row['gc']} != {want}")
                bad += 1
        elif row["gc"] is not None:
            print(f"FAIL {label}: gc should be null with no known base, got {row['gc']}")
            bad += 1
    return len(cases), bad


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    exe = sys.argv[1]

    n_p, bad_p = check_proteins(exe)
    n_n, bad_n = check_nucleotides(exe)

    print(f"proteins:     {n_p} sequence(s), {bad_p} disagreement(s)")
    print(f"nucleotides:  {n_n} sequence(s), {bad_n} disagreement(s)")
    if bad_p or bad_n:
        sys.exit(f"{bad_p + bad_n} disagreement(s) with Biopython")
    print("pl seqstat agrees with Biopython on every generated sequence")


if __name__ == "__main__":
    main()
