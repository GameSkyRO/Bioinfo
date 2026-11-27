"""
Transposable element (TE) simulator + de novo detector, with nested TEs.

Biology modelled (a "cut-and-paste" DNA transposon):

    TSD | TIR_left ... transposase ORF (ATG..stop) ... TIR_right | TSD

  * TIR = terminal inverted repeats (TIR_right = reverse complement of TIR_left).
  * ORF = the transposase gene between the two TIRs.
  * TSD = target site duplication created when the element inserts.

Nested insertions: a TE can land inside another TE. The host's sequence is
split around the newcomer, so the host's two ends are now further apart and
its interior contains a complete second element (flanked by its own TSD):

    TSD1 | TIR_a ..host.. TSD2 | TIR_b ..inner.. TIR_b' | TSD2 ..host.. TIR_a' | TSD1

Detection is de novo: no library of known TE sequences. It looks for the
structure itself: two inverted repeats, a bit apart, with an ORF between.
The resolver keeps candidates that are disjoint OR properly nested, and
rejects partial (crossing) overlaps, which cannot be real cut-and-paste TEs.

Only the standard library is needed.

Usage:
    python te_detector.py                          # simulated genome, seed 42
    python te_detector.py --seed 7 --nest 1
    python te_detector.py --benchmark 300          # accuracy for 0, 1, 2 nested TEs

    python te_detector.py --fasta genome.fasta     # scan real sequence(s)
    python te_detector.py --fasta genome.fasta --insert 3 --nest 1
        # plant 3 simulated TEs (1 of them nested) into the real sequence,
        # then check whether the detector recovers them

Note: the scan is O(length x max_len), fine for a few kb, slow beyond ~50 kb.
"""

import argparse
import os
import random
import re

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
STOPS = {"TAA", "TAG", "TGA"}
SENSE_CODONS = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"
                if a + b + c not in STOPS]

TIR_LEN = 12
TSD_LEN = 4


def revcomp(s):
    return "".join(COMP[b] for b in reversed(s))


def random_dna(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def random_orf(n_sense_codons, rng):
    """ATG + n sense codons + stop codon (a tiny 'transposase gene')."""
    return ("ATG" + "".join(rng.choice(SENSE_CODONS) for _ in range(n_sense_codons))
            + rng.choice(sorted(STOPS)))


# ---------------------------------------------------------------------------
# 0. Input
# ---------------------------------------------------------------------------

def read_fasta(path):
    """Return {name: sequence}. Headers, blank lines and case are handled.
    A file with no '>' header is read as one sequence named after the file."""
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(";"):
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = (line[1:].split() or ["unnamed"])[0], []
            else:
                if name is None:
                    name = os.path.splitext(os.path.basename(path))[0]
                buf.append(line.upper())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def acgt_chunks(seq, min_len):
    """Yield (offset, chunk) for every uninterrupted A/C/G/T run >= min_len.
    Ambiguity codes (N, R, Y, ...) split the sequence instead of crashing."""
    for m in re.finditer(r"[ACGT]+", seq):
        if len(m.group()) >= min_len:
            yield m.start(), m.group()


# ---------------------------------------------------------------------------
# 1. Simulation
# ---------------------------------------------------------------------------

def make_family(rng):
    """One TE family = a TIR, a transposase ORF and short spacers."""
    return {"tir": random_dna(TIR_LEN, rng),
            "spacer_l": random_dna(rng.randint(2, 5), rng),
            "orf": random_orf(rng.randint(5, 8), rng),
            "spacer_r": random_dna(rng.randint(2, 5), rng)}


def make_copy(fam, rng, p_tir_mutation=0.3):
    """Copy a family member; sometimes one TIR base has diverged."""
    left, right = fam["tir"], revcomp(fam["tir"])
    if rng.random() < p_tir_mutation:                # one diverged base in one arm
        def mutate(arm):
            arm = list(arm)
            k = rng.randrange(len(arm))
            arm[k] = rng.choice([b for b in "ACGT" if b != arm[k]])
            return "".join(arm)
        if rng.random() < 0.5:
            left = mutate(left)
        else:
            right = mutate(right)
    return left + fam["spacer_l"] + fam["orf"] + fam["spacer_r"] + right


def _site_ok(p, truth):
    """Is p a legal insertion point? For every existing TE, p must either be
    well inside it (clear of its TIRs) or well outside it (clear of its TSDs),
    so we never break a TIR or a TSD of an element we are not nesting into."""
    for t in truth:
        inside = t["start"] + TIR_LEN <= p <= t["end"] - TIR_LEN - TSD_LEN + 1
        outside = (p + TSD_LEN - 1 < t["start"] - TSD_LEN) or (p > t["end"] + TSD_LEN)
        if not (inside or outside):
            return False
    return True


def _insert_te(genome, truth, families, rng, nested):
    """Insert a new TE (with TSD) into `genome`, either inside a random existing
    TE (nested=True) or anywhere in the background (nested=False).
    Updates all ground-truth coordinates. Returns (genome, success)."""
    for _ in range(200):
        if nested:
            if not truth:
                return genome, False
            host = rng.choice(truth)
            lo = host["start"] + TIR_LEN
            hi = host["end"] - TIR_LEN - TSD_LEN + 1
        else:
            lo, hi = 0, len(genome) - TSD_LEN
        if hi < lo:
            continue
        p = rng.randint(lo, hi)
        if not _site_ok(p, truth):
            continue
        if not nested and any(t["start"] <= p <= t["end"] for t in truth):
            continue                                 # free insert must not land in a TE
        fam_id = rng.randrange(len(families))
        te = make_copy(families[fam_id], rng)
        tsd = genome[p:p + TSD_LEN]                  # target bases get duplicated
        ins = tsd + te
        genome = genome[:p] + ins + genome[p:]
        for t in truth:                              # shift coordinates
            if t["start"] >= p:
                t["start"] += len(ins)
                t["end"] += len(ins)
            elif t["end"] >= p:                      # host grows
                t["end"] += len(ins)
        truth.append({"family": f"F{fam_id + 1}", "start": p + TSD_LEN,
                      "end": p + len(ins) - 1, "tsd": tsd})
        return genome, True
    return genome, False


def _insert_nested(genome, truth, families, rng):
    return _insert_te(genome, truth, families, rng, nested=True)


def create_synthetic_genome(rng, n_families=2, n_tes=4, n_nested=0):
    """Return (genome, ground_truth). Genome length is 200-400 bp.
    n_tes counts ALL elements; n_nested of them are inserted inside others."""
    n_top = max(1, n_tes - n_nested)
    while True:
        families = [make_family(rng) for _ in range(n_families)]
        genome, truth = "", []
        for k in range(n_top):
            genome += random_dna(rng.randint(15, 30), rng)   # background
            tsd = random_dna(TSD_LEN, rng)
            fam_id = k % n_families if k < n_families else rng.randrange(n_families)
            te = make_copy(families[fam_id], rng)
            genome += tsd
            start = len(genome)
            genome += te
            truth.append({"family": f"F{fam_id + 1}", "start": start,
                          "end": len(genome) - 1, "tsd": tsd})
            genome += tsd                                    # duplicated target site
        genome += random_dna(rng.randint(15, 30), rng)

        ok = True
        for _ in range(n_tes - n_top):
            genome, done = _insert_nested(genome, truth, families, rng)
            ok &= done
        if ok and 200 <= len(genome) <= 400:
            for t in truth:
                t["length"] = t["end"] - t["start"] + 1
            return genome, sorted(truth, key=lambda t: t["start"])


def plant_tes(background, rng, n_insert, n_nested, n_families=2):
    """Plant simulated TEs into a real background sequence.
    First (n_insert - n_nested) go into the background, then n_nested go
    inside already-planted ones. Returns (genome, truth, n_planted)."""
    families = [make_family(rng) for _ in range(n_families)]
    genome, truth = background, []
    n_nested = min(n_nested, max(0, n_insert - 1))
    for k in range(n_insert):
        genome, _ = _insert_te(genome, truth, families, rng,
                               nested=k >= n_insert - n_nested)
    for t in truth:
        t["length"] = t["end"] - t["start"] + 1
    return genome, sorted(truth, key=lambda t: t["start"]), len(truth)


# ---------------------------------------------------------------------------
# 2. Detection
# ---------------------------------------------------------------------------

def find_orf(seq, min_codons=6):
    """Longest ATG...stop ORF in the 3 forward frames; returns (offset, codons) or None."""
    best = None
    for frame in range(3):
        i = frame
        while i + 3 <= len(seq):
            if seq[i:i + 3] == "ATG":
                j = i + 3
                while j + 3 <= len(seq) and seq[j:j + 3] not in STOPS:
                    j += 3
                if j + 3 <= len(seq):                        # a stop codon was reached
                    n = (j - i) // 3
                    if n >= min_codons and (best is None or n > best[1]):
                        best = (i, n)
                i = j + 3 if j + 3 <= len(seq) else len(seq)
            else:
                i += 3
    return best


def _contains(outer, inner, margin):
    """inner sits strictly inside outer, clear of outer's own TIRs."""
    return inner["start"] >= outer["start"] + margin and inner["end"] <= outer["end"] - margin


def _disjoint(a, b):
    return a["end"] < b["start"] or a["start"] > b["end"]


def detect_transposable_elements(genome, tir_len=TIR_LEN, min_tir_matches=11,
                                 min_len=35, max_len=220, min_orf_codons=6,
                                 require_orf=True, allow_nested=True):
    """
    Scan every (start, end) window. A window is a candidate TE if
      1. its two ends are inverted repeats (>= min_tir_matches of tir_len
         positions pair up as reverse complements), and
      2. (optionally) the interior contains an ORF.
    Candidates are then resolved greedily: best TIR score first, a flanking
    TSD adds a bonus, longer element wins ties. A candidate is kept if, against
    every element already kept, it is either disjoint or properly nested
    (allow_nested=True). Crossing overlaps and 'shifted by a few bases' near-
    duplicates are rejected. With allow_nested=False the old flat behaviour
    (no overlaps at all) is used, for comparison.
    """
    n = len(genome)
    candidates = []
    for i in range(n - min_len + 1):
        for j in range(i + min_len - 1, min(n, i + max_len)):
            m = sum(COMP[genome[j - t]] == genome[i + t] for t in range(tir_len))
            if m < min_tir_matches:
                continue
            orf = find_orf(genome[i + tir_len: j - tir_len + 1], min_orf_codons)
            if require_orf and orf is None:
                continue
            candidates.append({"start": i, "end": j, "tir_matches": m,
                               "orf_codons": orf[1] if orf else 0,
                               "tir": genome[i:i + tir_len]})

    # TSD evidence: identical bases flanking both ends = a real insertion site
    for c in candidates:
        l = genome[max(0, c["start"] - TSD_LEN): c["start"]]
        r = genome[c["end"] + 1: c["end"] + 1 + TSD_LEN]
        c["tsd"] = l if len(l) == TSD_LEN and l == r else None
    candidates.sort(key=lambda c: (-(c["tir_matches"] + (2 if c["tsd"] else 0)),
                                   -(c["end"] - c["start"])))

    def compatible(c, k):
        if _disjoint(c, k):
            return True
        return allow_nested and (_contains(k, c, tir_len) or _contains(c, k, tir_len))

    chosen = []
    for c in candidates:
        if all(compatible(c, k) for k in chosen):
            chosen.append(c)
    chosen.sort(key=lambda c: (c["start"], -c["end"]))
    for c in chosen:                                         # nesting depth for reporting
        c["depth"] = sum(k is not c and k["start"] < c["start"] and c["end"] < k["end"]
                         for k in chosen)
    return chosen


def detect_in_sequence(seq, **params):
    """Run the detector on each clean A/C/G/T stretch of `seq` and return hits
    in coordinates of the full sequence."""
    hits = []
    for off, chunk in acgt_chunks(seq, params.get("min_len", 35)):
        for h in detect_transposable_elements(chunk, **params):
            h["start"] += off
            h["end"] += off
            hits.append(h)
    return hits


# ---------------------------------------------------------------------------
# 3. Reporting / evaluation
# ---------------------------------------------------------------------------

def show_map(genome, hits, width=60):
    """Genome with TEs in UPPERCASE and background in lowercase.
    Nested TEs are also uppercase; see the hit list for nesting depth."""
    s = list(genome.lower())
    for h in hits:
        for p in range(h["start"], h["end"] + 1):
            s[p] = s[p].upper()
    s = "".join(s)
    for k in range(0, len(s), width):
        print(f"{k:>6}  {s[k:k + width]}")


def roles(truth):
    """Label each true TE: 'nested' (inside another), 'host' (contains another,
    not itself nested), or 'free' (no overlap with anything)."""
    out = []
    for t in truth:
        inner = any(o is not t and o["start"] < t["start"] and t["end"] < o["end"]
                    for o in truth)
        outer = any(o is not t and t["start"] < o["start"] and o["end"] < t["end"]
                    for o in truth)
        out.append("nested" if inner else "host" if outer else "free")
    return out


def score(truth, hits):
    """Returns ({role: [exact_found, total]}, false_positives)."""
    by_role = {"free": [0, 0], "host": [0, 0], "nested": [0, 0]}
    for t, r in zip(truth, roles(truth)):
        by_role[r][1] += 1
        by_role[r][0] += any(t["start"] == h["start"] and t["end"] == h["end"] for h in hits)
    fp = sum(not any(t["start"] == h["start"] and t["end"] == h["end"] for t in truth)
             for h in hits)
    return by_role, fp


def print_truth(truth):
    print("--- Planted / true TEs (0-based, inclusive) ---")
    for t, r in zip(truth, roles(truth)):
        print(f"{t['family']}  start={t['start']:>6}  end={t['end']:>6}  "
              f"len={t['length']:>4}  TSD={t['tsd']}  role={r}")


def print_hits(hits):
    if not hits:
        print("  (no candidate elements found)")
    for h in hits:
        pad = "  " * h["depth"]
        print(f"{pad}start={h['start']:>6}  end={h['end']:>6}  "
              f"len={h['end'] - h['start'] + 1:>4}  TIR={h['tir']}  "
              f"TIR match={h['tir_matches']}/{TIR_LEN}  ORF={h['orf_codons']} codons  "
              f"TSD={h['tsd']}  depth={h['depth']}")


def print_score(truth, hits):
    by_role, fp = score(truth, hits)
    found = sum(v[0] for v in by_role.values())
    print(f"\nExact matches: {found}/{len(truth)}   false positives: {fp}")
    print("By role: " + ", ".join(f"{r} {v[0]}/{v[1]}"
                                  for r, v in by_role.items() if v[1]))


def run_benchmark(n_genomes, n_nested, allow_nested):
    agg = {"free": [0, 0], "host": [0, 0], "nested": [0, 0]}
    fp_total = 0
    for s in range(n_genomes):
        rng = random.Random(s)
        n_tes = rng.choice([3, 4])
        genome, truth = create_synthetic_genome(rng, n_tes=n_tes, n_nested=n_nested)
        hits = detect_transposable_elements(genome, allow_nested=allow_nested)
        by_role, fp = score(truth, hits)
        for r in agg:
            agg[r][0] += by_role[r][0]
            agg[r][1] += by_role[r][1]
        fp_total += fp
    tot = sum(v[1] for v in agg.values())
    found = sum(v[0] for v in agg.values())
    parts = [f"{r}: {v[0]}/{v[1]}" for r, v in agg.items() if v[1]]
    label = "nested-aware" if allow_nested else "flat (old)  "
    print(f"  nest={n_nested}  {label}  exact {found}/{tot} = {100 * found / tot:5.1f}%"
          f"   [{', '.join(parts)}]   false positives: {fp_total}")


# ---------------------------------------------------------------------------
# 4. Main
# ---------------------------------------------------------------------------

def run_fasta(args, params):
    records = read_fasta(args.fasta)
    if not records:
        print(f"No sequences found in {args.fasta}")
        return
    rng = random.Random(args.seed)

    for name, seq in records.items():
        n_bad = sum(b not in "ACGT" for b in seq)
        print("=" * 72)
        print(f"Record: {name}   length: {len(seq)} bp   non-ACGT bases: {n_bad}")
        if len(seq) > 50_000:
            print("  warning: long sequence, the window scan may take a long time")

        truth = None
        if args.insert:
            if n_bad:                                # planting needs clean coordinates
                seq = re.sub(r"[^ACGT]", "", seq)
                print(f"  removed {n_bad} non-ACGT bases before planting TEs")
            seq, truth, n_planted = plant_tes(seq, rng, args.insert, args.nest)
            print(f"  planted {n_planted} simulated TE(s) "
                  f"({sum(r == 'nested' for r in roles(truth))} nested); "
                  f"new length {len(seq)} bp\n")
            print_truth(truth)
            print()

        hits = detect_in_sequence(seq, **params)
        print("--- Detected (no TE library used) ---")
        print_hits(hits)

        if truth is not None:
            print_score(truth, hits)

        if args.map and len(seq) <= args.map_limit:
            print("\n--- Map (UPPERCASE = detected TE) ---")
            show_map(seq, hits)
        elif args.map:
            print(f"\n(map skipped: sequence longer than --map-limit {args.map_limit})")
        print()


def run_simulation(args, params):
    rng = random.Random(args.seed)
    n_tes = rng.choice([3, 4])
    genome, truth = create_synthetic_genome(rng, n_tes=n_tes,
                                            n_nested=min(args.nest, n_tes - 1))
    print(f"Simulated genome length: {len(genome)} bp\n")
    print_truth(truth)
    hits = detect_transposable_elements(genome, **params)
    print("\n--- Detected (no TE library used) ---")
    print_hits(hits)
    print_score(truth, hits)
    print("\n--- Map (UPPERCASE = detected TE) ---")
    show_map(genome, hits)


def main():
    ap = argparse.ArgumentParser(
        description="De novo detection of TIR transposons (simulated or from FASTA).")
    ap.add_argument("--fasta", help="FASTA (or plain sequence) file to scan")
    ap.add_argument("--insert", type=int, default=0,
                    help="with --fasta: plant N simulated TEs into each record "
                         "and score the detector against them")
    ap.add_argument("--nest", type=int, default=2,
                    help="how many TEs are inserted inside other TEs "
                         "(simulation, or with --insert)")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--benchmark", type=int, default=0,
                    help="run N random genomes per setting and report accuracy")
    ap.add_argument("--map", action=argparse.BooleanOptionalAction, default=True,
                    help="print the uppercase/lowercase sequence map (default on)")
    ap.add_argument("--map-limit", type=int, default=5000,
                    help="skip the map for sequences longer than this")
    # detector parameters
    ap.add_argument("--min-tir-matches", type=int, default=11)
    ap.add_argument("--min-len", type=int, default=35)
    ap.add_argument("--max-len", type=int, default=220)
    ap.add_argument("--min-orf-codons", type=int, default=6)
    args = ap.parse_args()

    params = dict(min_tir_matches=args.min_tir_matches, min_len=args.min_len,
                  max_len=args.max_len, min_orf_codons=args.min_orf_codons)

    if args.benchmark:
        print(f"{args.benchmark} random genomes per row, exact (start,end) recovery\n")
        for nest in (0, 1, 2):
            run_benchmark(args.benchmark, nest, allow_nested=False)
            run_benchmark(args.benchmark, nest, allow_nested=True)
    elif args.fasta:
        run_fasta(args, params)
    else:
        run_simulation(args, params)


if __name__ == "__main__":
    main()