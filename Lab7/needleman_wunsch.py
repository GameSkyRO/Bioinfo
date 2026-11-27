"""
Needleman-Wunsch global alignment of two DNA sequences - simple Tkinter GUI.

Rules (same as the professor's VB6 example):
  * first row / first column are initialised with  gap * index
  * every other cell:  max( diag + S(a, b),  up + gap,  left + gap )
      S(a, b) = match     if a == b
              = mismatch  otherwise
  * traceback starts at the bottom-right cell and, at each step, follows the
    first rule that reproduces the cell value: diagonal, then up, then left.
"""

import tkinter as tk
from tkinter import ttk, messagebox

DEFAULT_S1 = "ACCGTGAAGCCAATAC"
DEFAULT_S2 = "AGCGTGCAGCCAATAC"
DEFAULT_MATCH = 2
DEFAULT_MISMATCH = -1
DEFAULT_GAP = -2


# --------------------------------------------------------------------------- #
#  Algorithm
# --------------------------------------------------------------------------- #
def score(a, b, match, mismatch):
    return match if a == b else mismatch


def build_matrix(s1, s2, match, mismatch, gap):
    """Score matrix of size (len(s1)+1) x (len(s2)+1). Rows = s1, cols = s2."""
    n, m = len(s1), len(s2)
    M = [[0] * (m + 1) for _ in range(n + 1)]

    # initialisation: gap penalty * index
    for i in range(n + 1):
        M[i][0] = i * gap
    for j in range(m + 1):
        M[0][j] = j * gap

    # fill
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = M[i - 1][j - 1] + score(s1[i - 1], s2[j - 1], match, mismatch)
            up = M[i - 1][j] + gap      # gap in s2
            left = M[i][j - 1] + gap    # gap in s1
            M[i][j] = max(diag, up, left)
    return M


def traceback(M, s1, s2, match, mismatch, gap):
    """Rebuild the alignment from the bottom-right corner to (0, 0)."""
    i, j = len(s1), len(s2)
    a1, a2 = [], []
    path = [(i, j)]

    while i > 0 or j > 0:
        if i > 0 and j > 0 and M[i][j] == M[i - 1][j - 1] + score(s1[i - 1], s2[j - 1], match, mismatch):
            a1.append(s1[i - 1]); a2.append(s2[j - 1])
            i -= 1; j -= 1
        elif i > 0 and M[i][j] == M[i - 1][j] + gap:
            a1.append(s1[i - 1]); a2.append("-")
            i -= 1
        else:  # j > 0 and came from the left
            a1.append("-"); a2.append(s2[j - 1])
            j -= 1
        path.append((i, j))

    return "".join(reversed(a1)), "".join(reversed(a2)), path[::-1]


def needleman_wunsch(s1, s2, match, mismatch, gap):
    M = build_matrix(s1, s2, match, mismatch, gap)
    a1, a2, path = traceback(M, s1, s2, match, mismatch, gap)
    bars = "".join("|" if x == y else " " for x, y in zip(a1, a2))
    matches = bars.count("|")
    return {
        "matrix": M,
        "align1": a1,
        "align2": a2,
        "bars": bars,
        "path": path,
        "score": M[len(s1)][len(s2)],
        "matches": matches,
        "length": len(a1),
        "similarity": 100.0 * matches / len(a1) if a1 else 0.0,
    }


def matrix_to_text(M, s1, s2, path=None):
    """Plain-text table; cells on the traceback path are marked with *."""
    on_path = set(path or [])
    w = max(4, max(len(str(v)) for row in M for v in row) + 2)
    header = " " * w + " " * w + "".join(c.rjust(w) for c in s2)
    lines = [header]
    for i, row in enumerate(M):
        label = (" " if i == 0 else s1[i - 1]).rjust(w)
        cells = "".join(
            ((str(v) + "*") if (i, j) in on_path else str(v)).rjust(w)
            for j, v in enumerate(row)
        )
        lines.append(label + cells)
    return "\n".join(lines)


# --------------------------------------------------------------------------- #
#  GUI
# --------------------------------------------------------------------------- #
class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Needleman-Wunsch - Global DNA Alignment")
        self.geometry("1150x720")

        # ---- inputs ----
        top = ttk.LabelFrame(self, text="Input")
        top.pack(fill="x", padx=8, pady=6)

        ttk.Label(top, text="S1:").grid(row=0, column=0, sticky="e", padx=4, pady=3)
        self.s1 = ttk.Entry(top, width=70, font=("Consolas", 11))
        self.s1.grid(row=0, column=1, columnspan=6, sticky="we", pady=3)
        self.s1.insert(0, DEFAULT_S1)

        ttk.Label(top, text="S2:").grid(row=1, column=0, sticky="e", padx=4, pady=3)
        self.s2 = ttk.Entry(top, width=70, font=("Consolas", 11))
        self.s2.grid(row=1, column=1, columnspan=6, sticky="we", pady=3)
        self.s2.insert(0, DEFAULT_S2)

        self.match = self._param(top, "Match:", DEFAULT_MATCH, 2, 0)
        self.mismatch = self._param(top, "Mismatch:", DEFAULT_MISMATCH, 2, 2)
        self.gap = self._param(top, "Gap:", DEFAULT_GAP, 2, 4)

        ttk.Button(top, text="Align", command=self.run).grid(row=2, column=6, padx=8, pady=4, sticky="e")
        top.columnconfigure(6, weight=1)

        # ---- output ----
        body = ttk.PanedWindow(self, orient="horizontal")
        body.pack(fill="both", expand=True, padx=8, pady=6)

        left = ttk.LabelFrame(body, text="Result")
        self.out = tk.Text(left, font=("Consolas", 10), wrap="none")
        ys = ttk.Scrollbar(left, orient="vertical", command=self.out.yview)
        xs = ttk.Scrollbar(left, orient="horizontal", command=self.out.xview)
        self.out.configure(yscrollcommand=ys.set, xscrollcommand=xs.set)
        ys.pack(side="right", fill="y")
        xs.pack(side="bottom", fill="x")
        self.out.pack(fill="both", expand=True)
        body.add(left, weight=3)

        right = ttk.LabelFrame(body, text="Score matrix heatmap (white = traceback path)")
        self.canvas = tk.Canvas(right, bg="white", width=420, height=420)
        self.canvas.pack(fill="both", expand=True)
        self.canvas.bind("<Configure>", lambda e: self.draw_heatmap())
        body.add(right, weight=2)

        self.result = None
        self.bind("<Return>", lambda e: self.run())
        self.run()

    def _param(self, parent, label, value, row, col):
        ttk.Label(parent, text=label).grid(row=row, column=col, sticky="e", padx=4)
        e = ttk.Entry(parent, width=6, justify="center")
        e.grid(row=row, column=col + 1, sticky="w", pady=4)
        e.insert(0, str(value))
        return e

    def run(self):
        s1 = self.s1.get().upper().replace(" ", "")
        s2 = self.s2.get().upper().replace(" ", "")
        try:
            match = float(self.match.get())
            mismatch = float(self.mismatch.get())
            gap = float(self.gap.get())
        except ValueError:
            messagebox.showerror("Error", "Match, mismatch and gap must be numbers.")
            return
        if not s1 or not s2:
            messagebox.showerror("Error", "Both sequences must be non-empty.")
            return
        bad = set(s1 + s2) - set("ACGTU")
        if bad:
            messagebox.showwarning("Warning", f"Non-DNA characters found: {''.join(sorted(bad))}")
        # keep integers looking like integers in the output
        match, mismatch, gap = (int(x) if x.is_integer() else x for x in (match, mismatch, gap))

        r = needleman_wunsch(s1, s2, match, mismatch, gap)
        r["s1"], r["s2"] = s1, s2
        self.result = r

        txt = []
        txt.append(f"Parameters: match = {match}, mismatch = {mismatch}, gap = {gap}\n")
        txt.append("Alignment:\n")
        txt.append("  " + r["align1"])
        txt.append("  " + r["bars"])
        txt.append("  " + r["align2"] + "\n")
        txt.append(f"Score      = {r['score']}")
        txt.append(f"Matches    = {r['matches']}")
        txt.append(f"Length     = {r['length']}")
        txt.append(f"Similarity = {r['similarity']:.2f} %\n")
        txt.append("Score matrix (rows = S1, cols = S2, * = traceback path):\n")
        txt.append(matrix_to_text(r["matrix"], s1, s2, r["path"]))

        self.out.delete("1.0", "end")
        self.out.insert("1.0", "\n".join(txt))
        self.draw_heatmap()

    def draw_heatmap(self):
        c = self.canvas
        c.delete("all")
        if not self.result:
            return
        M, path = self.result["matrix"], set(self.result["path"])
        rows, cols = len(M), len(M[0])
        W, H = c.winfo_width(), c.winfo_height()
        cw, ch = W / cols, H / rows
        vals = [v for row in M for v in row]
        vmax, vmin = max(max(vals), 0), min(min(vals), 0)

        for i in range(rows):
            for j in range(cols):
                v = M[i][j]
                if (i, j) in path:
                    color = "#ffffff"
                elif v >= 0:
                    r = int(255 * v / vmax) if vmax else 0
                    color = f"#{r:02x}0037"
                else:
                    g = int(255 * -v / -vmin) if vmin else 0
                    color = f"#00{g:02x}37"
                c.create_rectangle(j * cw, i * ch, (j + 1) * cw, (i + 1) * ch,
                                   fill=color, outline="#333333")
                if cw > 18 and ch > 14:
                    c.create_text((j + 0.5) * cw, (i + 0.5) * ch, text=str(v),
                                  fill="black" if (i, j) in path else "white",
                                  font=("Consolas", 8))


if __name__ == "__main__":
    App().mainloop()
