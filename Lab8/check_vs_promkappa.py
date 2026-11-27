"""
Check that dna_patterns.py produces the same pattern as PromKappa 3.0.

promkappa_* below are line-by-line ports of the VB6 source
(Kappa.bas -> IC, CG.frm -> Procesare_Click), keeping its 1-based Mid()
indexing, its window loop  For i = 1 To lungimeADN - Fereastra  and its
"sensitive" C+G formula. Each promoter in the FASTA is run through both
implementations and the window values and pattern centres are compared.

usage:  python check_vs_promkappa.py [fasta] [max_sequences]
"""
import sys
from dna_patterns import pattern, read_fasta, clean


def Mid(s, start, length=None):            # VB6 Mid(), 1-based
    return s[start - 1:] if length is None else s[start - 1:start - 1 + length]


def promkappa_IC(S1):                       # Kappa.bas
    mx = len(S1) - 1
    total = 0.0
    for u in range(1, mx + 1):
        s2 = Mid(S1, u + 1)
        count = 0
        for i in range(1, len(s2) + 1):
            if Mid(S1, i, 1) == Mid(s2, i, 1):
                count += 1
        total += count / len(s2) * 100
    return round(total / mx, 2)


def promkappa_pattern(secventaADN, Fereastra=30, step=1):   # CG.frm
    s = secventaADN.lower()
    a = s.count("a"); c = s.count("c"); g = s.count("g"); t = s.count("t")
    Toltal_CG_Procent = (100 / (c + g + t + a)) * (c + g)
    aa, bb = [], []
    for i in range(1, len(s) - Fereastra + 1, step):        # To lungimeADN - Fereastra
        a = c = g = t = 0
        fereastra_continut = ""
        for j in range(1, Fereastra + 1):
            nucleotida = Mid(s, i + j - 1, 1)
            fereastra_continut += nucleotida
            if nucleotida == "a": a += 1
            if nucleotida == "c": c += 1
            if nucleotida == "g": g += 1
            if nucleotida == "t": t += 1
        aa.append((Toltal_CG_Procent / (c + g + t + a)) * (c + g))   # sensitive C+G
        bb.append(promkappa_IC(fereastra_continut))
    return aa, bb, (sum(aa) / len(aa), sum(bb) / len(bb))


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "promkappa_data/gene_promoters_complete.fa"
    limit = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    recs = read_fasta(path)[:limit]
    worst_cg = worst_ic = worst_centre = 0.0
    skipped = 0
    for name, seq in recs:
        seq = clean(seq)
        if "N" in seq:                      # PromKappa ignores N in the denominator
            skipped += 1
            continue
        pts, centre = pattern(seq, 30, 1, promkappa=True)
        aa, bb, pk_centre = promkappa_pattern(seq, 30, 1)
        assert len(pts) == len(aa), (name, len(pts), len(aa))
        worst_cg = max(worst_cg, max(abs(p[1] - x) for p, x in zip(pts, aa)))
        worst_ic = max(worst_ic, max(abs(p[2] - y) for p, y in zip(pts, bb)))   # bb is rounded to 2 dp
        worst_centre = max(worst_centre, abs(centre[0] - pk_centre[0]), abs(centre[1] - pk_centre[1]))
    n = len(recs) - skipped
    print(f"compared {n} promoters ({skipped} skipped because they contain N)")
    print(f"max |CG  difference| per window : {worst_cg:.6f}")
    print(f"max |IC  difference| per window : {worst_ic:.6f}   (PromKappa rounds IC to 2 decimals)")
    print(f"max |centre difference|         : {worst_centre:.6f}")
    ok = worst_cg < 1e-9 and worst_ic <= 0.005 + 1e-9 and worst_centre <= 0.005
    print("RESULT:", "SAME PATTERN as PromKappa" if ok else "DIFFERENT from PromKappa")


if __name__ == "__main__":
    main()
