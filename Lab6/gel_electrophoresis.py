"""
Agarose gel electrophoresis simulation.

Uses the sequence and enzymes from restriction_digest.py, digests the DNA,
and draws a virtual gel:

    Lane 1: DNA ladder (size marker)
    Lane 2: uncut DNA
    Lane 3..5: single digests (EcoRI, BamHI, HindIII)
    Lane 6: combined digest (all three enzymes)

Migration model: in agarose, the distance a linear DNA fragment travels is
roughly proportional to -log10(size). Small fragments travel further.
Bands are brighter for longer fragments (more DNA mass -> more dye bound).
"""

import math
import matplotlib.pyplot as plt

from restriction_digest import sequence, enzymes, clean, find_sites, digest

# Standard 1 kb-style ladder (bp)
LADDER = [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 750, 500, 250]

MIN_BP, MAX_BP = 100, 12000     # resolution range of the simulated gel
GEL_LENGTH = 100                # well (0) to bottom of gel (100)


def migration(size_bp):
    """Distance travelled from the well (0 = well, GEL_LENGTH = bottom)."""
    size_bp = max(MIN_BP, min(MAX_BP, size_bp))
    lo, hi = math.log10(MIN_BP), math.log10(MAX_BP)
    frac = (hi - math.log10(size_bp)) / (hi - lo)      # 0 for big, 1 for small
    return 5 + frac * (GEL_LENGTH - 10)


def cut_positions(seq, enz_list):
    cuts = []
    for enz in enz_list:
        cuts += [p + enz["cut"] for p in find_sites(seq, enz["site"])]
    return cuts


def fragment_sizes(seq, enz_list):
    return [end - start for start, end, _ in digest(seq, cut_positions(seq, enz_list))]


def build_lanes(seq):
    lanes = [("Ladder", LADDER), ("Uncut", [len(seq)])]
    for enz in enzymes:
        lanes.append((enz["name"], fragment_sizes(seq, [enz])))
    lanes.append(("All 3", fragment_sizes(seq, enzymes)))
    return lanes


def draw_gel(lanes, filename="gel.png"):
    fig, ax = plt.subplots(figsize=(1.4 * len(lanes) + 1.5, 7))
    ax.set_facecolor("#111111")
    lane_w = 0.7
    ran_off = []

    for i, (name, sizes) in enumerate(lanes):
        x = i + 1
        # well
        ax.add_patch(plt.Rectangle((x - lane_w / 2, -2), lane_w, 2,
                                   color="#444444"))
        max_size = max(sizes)
        for s in sizes:
            if s < MIN_BP:          # too small: runs off the gel / not visible
                ran_off.append(f"{name}: {s} bp")
                continue
            y = migration(s)
            # brightness proportional to fragment mass (relative in lane)
            alpha = 0.35 + 0.65 * (s / max_size) if name != "Ladder" else 0.85
            ax.add_patch(plt.Rectangle((x - lane_w / 2, y - 0.6), lane_w, 1.2,
                                       color="#ff8a3d", alpha=alpha))
            if name == "Ladder":
                ax.text(x - lane_w / 2 - 0.08, y, f"{s}", color="white",
                        fontsize=7, ha="right", va="center")
            else:
                ax.text(x + lane_w / 2 + 0.05, y, f"{s}", color="#bbbbbb",
                        fontsize=7, ha="left", va="center")

    ax.set_xlim(0.2, len(lanes) + 0.8)
    ax.set_ylim(GEL_LENGTH, -4)          # wells at the top, DNA runs down
    ax.set_xticks(range(1, len(lanes) + 1))
    ax.set_xticklabels([n for n, _ in lanes])
    ax.xaxis.tick_top()
    ax.set_yticks([])
    ax.set_title("Simulated agarose gel electrophoresis (sizes in bp)", pad=30)
    ax.text(len(lanes) + 0.7, GEL_LENGTH - 2, "(+)", color="red",
            ha="right", fontsize=12)
    ax.text(len(lanes) + 0.7, -2.5, "(-)", color="white",
            ha="right", fontsize=12)

    if ran_off:
        note = f"Not visible (< {MIN_BP} bp, ran off the gel): " + ", ".join(ran_off)
        fig.text(0.5, 0.01, note, ha="center", fontsize=8)
        print(note)

    plt.tight_layout(rect=(0, 0.03, 1, 1))
    plt.savefig(filename, dpi=150)
    print(f"Gel image saved to {filename}")
    plt.show()


def main():
    seq = clean(sequence)
    lanes = build_lanes(seq)
    print(f"Sequence length: {len(seq)} bp\n")
    for name, sizes in lanes:
        print(f"{name:>8}: {sorted(sizes, reverse=True)}")
    print()
    draw_gel(lanes)


if __name__ == "__main__":
    main()
