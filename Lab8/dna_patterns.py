"""
DNA patterns (objective digital stains) from promoter sequences.

For every sliding window (SW) of length L the app computes
  * C+G %                      CG(w) = 100 * (#C + #G) / |w|
  * information content (IC)   Kappa index of coincidence, as in PromKappa:

        IC(s) = ( sum_{u=1}^{|s|-1}  [ sum_{i=1}^{|s|-u} f(x_i, x_{i+u}) ] / (|s|-u) * 100 ) / (|s|-1)
        f(a, b) = 1 if a == b else 0

    i.e. the sequence is compared with itself shifted by u = 1..|s|-1 positions;
    for each shift we take the % of positions that coincide, then average them.

The pattern is the cloud of points (CG, IC), one per window. Its centre of
weight is the mean point (mean CG, mean IC). When several sequences are loaded
(FASTA), the centre of every pattern is plotted on a second chart.

"PromKappa mode" reproduces two quirks of the original VB6 code:
  * its window loop is  For i = 1 To len - L  -> the last window is skipped
  * "sensitive" C+G:  CG(w) = CG(whole seq) / L * (#C + #G in w)
"""

import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

TEST_SEQ = "CGGACTGATCTATCT" + "A" * 27 + "CGTAGCATCTATCGATCTATCTAGCGATCTA"
DEFAULT_L = 30


# --------------------------------------------------------------------------- #
#  Core functions
# --------------------------------------------------------------------------- #
def cg_content(s):
    """C+G percentage of a sequence."""
    s = s.upper()
    return 100.0 * (s.count("C") + s.count("G")) / len(s) if s else 0.0


def information_content(s):
    """Kappa index of coincidence (PromKappa 'IC'), in %."""
    n = len(s)
    if n < 2:
        return 0.0
    total = 0.0
    for u in range(1, n):                      # shift
        matches = sum(1 for i in range(n - u) if s[i] == s[i + u])
        total += matches / (n - u) * 100
    return total / (n - 1)


def sliding_windows(seq, L, step=1, promkappa=False):
    last_start = len(seq) - L + (0 if promkappa else 1)
    return [(i, seq[i:i + L]) for i in range(0, max(last_start, 0), step)]


def pattern(seq, L=DEFAULT_L, step=1, promkappa=False, sigma=False):
    """Return per-window (position, CG, IC) and the centre of weight.
    Same maths as cg_content / information_content, vectorised over all
    windows with numpy so thousands of promoters run in seconds."""
    seq = clean(seq)
    n_win = len(seq) - L + (0 if promkappa else 1)
    if L < 2 or n_win <= 0:
        raise ValueError(f"Sequence ({len(seq)} nt) is shorter than the window ({L}).")
    a = np.frombuffer(seq.encode(), dtype=np.uint8)
    W = sliding_window_view(a, L)[:n_win:step]              # windows x L
    cgn = ((W == ord("C")) | (W == ord("G"))).sum(axis=1)
    cg = cg_content(seq) / L * cgn if promkappa else 100.0 * cgn / L
    ic = np.zeros(len(W))
    for u in range(1, L):
        ic += (W[:, :-u] == W[:, u:]).mean(axis=1) * 100
    ic /= L - 1
    if sigma:                       # whiteboard form: sigma(s) = 100 - Kappa IC
        ic = 100 - ic
    pos = np.arange(len(W)) * step + 1
    pts = list(zip(pos.tolist(), cg.tolist(), ic.tolist()))
    return pts, (float(cg.mean()), float(ic.mean()))


def clean(seq):
    return "".join(c for c in seq.upper() if c in "ACGTN")


def read_fasta(path):
    recs, name, buf = [], None, []
    with open(path, encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line[1:].strip() or f"seq{len(recs) + 1}", []
            elif line:
                buf.append(line)
    if name is not None:
        recs.append((name, "".join(buf)))
    elif buf:                                   # plain text, no header
        recs.append(("sequence", "".join(buf)))
    return recs


# --------------------------------------------------------------------------- #
#  GUI
# --------------------------------------------------------------------------- #
class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("DNA patterns - C+G % and Kappa IC (sliding window)")
        self.geometry("1300x820")
        self.centres = []        # (name, cg, ic)

        top = ttk.LabelFrame(self, text="Input")
        top.pack(fill="x", padx=8, pady=6)
        ttk.Label(top, text="Sequence:").grid(row=0, column=0, sticky="ne", padx=4)
        self.seq = tk.Text(top, height=3, font=("Consolas", 10), wrap="char")
        self.seq.grid(row=0, column=1, columnspan=9, sticky="we", pady=3)
        self.seq.insert("1.0", TEST_SEQ)

        ttk.Label(top, text="Window L:").grid(row=1, column=0, sticky="e", padx=4)
        self.L = ttk.Entry(top, width=6, justify="center"); self.L.insert(0, str(DEFAULT_L))
        self.L.grid(row=1, column=1, sticky="w")
        ttk.Label(top, text="Step:").grid(row=1, column=2, sticky="e", padx=4)
        self.step = ttk.Entry(top, width=6, justify="center"); self.step.insert(0, "1")
        self.step.grid(row=1, column=3, sticky="w")
        self.pk = tk.BooleanVar(value=False)
        ttk.Checkbutton(top, text="PromKappa mode (sensitive C+G, skip last window)",
                        variable=self.pk).grid(row=1, column=4, padx=10)
        self.sigma = tk.BooleanVar(value=False)
        ttk.Checkbutton(top, text="IC as 100 - Kappa (whiteboard sigma)",
                        variable=self.sigma).grid(row=2, column=4, padx=10, sticky="w")
        ttk.Button(top, text="Analyze sequence", command=self.analyze_text).grid(row=1, column=5, padx=4)
        ttk.Button(top, text="Open FASTA (promoters)...", command=self.open_fasta).grid(row=1, column=6, padx=4)
        ttk.Button(top, text="Clear centres", command=self.clear_centres).grid(row=1, column=7, padx=4)
        top.columnconfigure(9, weight=1)

        body = ttk.PanedWindow(self, orient="horizontal")
        body.pack(fill="both", expand=True, padx=8, pady=6)

        left = ttk.LabelFrame(body, text="Results")
        self.out = tk.Text(left, font=("Consolas", 9), wrap="none", width=52)
        ys = ttk.Scrollbar(left, orient="vertical", command=self.out.yview)
        self.out.configure(yscrollcommand=ys.set)
        ys.pack(side="right", fill="y"); self.out.pack(fill="both", expand=True)
        body.add(left, weight=1)

        right = ttk.Frame(body)
        self.fig = Figure(figsize=(8, 7), dpi=95)
        self.ax_sig = self.fig.add_subplot(2, 2, (1, 2))
        self.ax_pat = self.fig.add_subplot(2, 2, 3)
        self.ax_cen = self.fig.add_subplot(2, 2, 4)
        self.fig.tight_layout(pad=2.5)
        self.canvas = FigureCanvasTkAgg(self.fig, master=right)
        NavigationToolbar2Tk(self.canvas, right)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        body.add(right, weight=3)

        self.analyze_text()

    # -- helpers -------------------------------------------------------------
    def params(self):
        return int(self.L.get()), int(self.step.get()), self.pk.get()

    def analyze_text(self):
        try:
            L, step, pk = self.params()
            seq = clean(self.seq.get("1.0", "end"))
            pts, centre = pattern(seq, L, step, pk, self.sigma.get())
        except ValueError as e:
            messagebox.showerror("Error", str(e)); return
        self.centres.append((f"seq{len(self.centres) + 1}", *centre))
        self.report([("input sequence", seq, pts, centre)], L, step, pk)
        self.plot_pattern("input sequence", pts, centre)
        self.plot_centres()

    def open_fasta(self):
        path = filedialog.askopenfilename(filetypes=[("FASTA / text", "*.fa *.fasta *.fna *.txt"), ("All", "*.*")])
        if not path:
            return
        recs = read_fasta(path)
        if not recs:
            messagebox.showerror("Error", "No sequences found."); return
        L, step, pk = self.params()
        results = []
        for name, s in recs:
            s = clean(s)
            try:
                pts, centre = pattern(s, L, step, pk, self.sigma.get())
            except ValueError:
                continue
            results.append((name, s, pts, centre))
            self.centres.append((name, *centre))
        if not results:
            messagebox.showerror("Error", "All sequences are shorter than the window."); return
        self.seq.delete("1.0", "end"); self.seq.insert("1.0", results[0][1])
        self.report(results, L, step, pk)
        self.plot_pattern(results[0][0], results[0][2], results[0][3])
        self.plot_centres()

    def clear_centres(self):
        self.centres.clear(); self.plot_centres()

    # -- output --------------------------------------------------------------
    def report(self, results, L, step, pk):
        sg = self.sigma.get()
        t = [f"L = {L}, step = {step}, PromKappa mode = {pk}, IC = {'100 - Kappa' if sg else 'Kappa'}\n"]
        for name, s, pts, (mc, mi) in results:
            ic_whole = information_content(s)
            t.append(f"== {name[:60]}  ({len(s)} nt, {len(pts)} windows)")
            t.append(f"  whole seq : CG = {cg_content(s):.2f} %   IC = {100 - ic_whole if sg else ic_whole:.2f}")
            t.append(f"  centre    : CG = {mc:.2f} %   IC = {mi:.2f}")
            t.append(f"  window 1  : CG = {pts[0][1]:.2f} %   IC = {pts[0][2]:.2f}\n")
        if len(results) > 1:
            mx = sum(r[3][0] for r in results) / len(results)
            my = sum(r[3][1] for r in results) / len(results)
            t.insert(1, f"{len(results)} patterns, mean of centres: CG = {mx:.2f} %   IC = {my:.2f}\n")
            del t[42:]                      # keep the text box light; charts show everything
            t.append("... (first 10 sequences listed)")
        if len(results) == 1:
            t.append(" pos     CG%      IC")
            t += [f"{p:4d}  {c:7.2f}  {i:7.2f}" for p, c, i in results[0][2]]
        self.out.delete("1.0", "end"); self.out.insert("1.0", "\n".join(t))

    def plot_pattern(self, name, pts, centre):
        pos = [p[0] for p in pts]; cg = [p[1] for p in pts]; ic = [p[2] for p in pts]
        a = self.ax_sig; a.clear()
        a.plot(pos, cg, color="tab:red", label="C+G %")
        a.plot(pos, ic, color="tab:blue", label="IC (Kappa)")
        a.set_title(f"Pattern along the sequence: {name[:50]}"); a.set_xlabel("window start")
        a.set_ylabel("%"); a.legend(loc="upper right"); a.grid(alpha=.3)

        a = self.ax_pat; a.clear()
        a.scatter(cg, ic, s=12, c=pos, cmap="viridis")
        a.plot(*centre, "o", ms=10, mfc="none", mec="black", mew=2, label="centre of weight")
        a.set_title("Pattern (C+G vs IC)"); a.set_xlabel("C+G %"); a.set_ylabel("IC")
        a.legend(loc="best", fontsize=8); a.grid(alpha=.3)
        self.canvas.draw_idle()

    def plot_centres(self):
        a = self.ax_cen; a.clear()
        if self.centres:
            xs = [c[1] for c in self.centres]; ys = [c[2] for c in self.centres]
            a.scatter(xs, ys, s=18, color="tab:purple")
            if len(self.centres) > 1:
                a.plot(sum(xs) / len(xs), sum(ys) / len(ys), "o", ms=10, mfc="none",
                       mec="red", mew=2, label="mean of centres")
                a.legend(loc="best", fontsize=8)
        a.set_title(f"Centres of patterns (n = {len(self.centres)})")
        a.set_xlabel("C+G %"); a.set_ylabel("IC"); a.grid(alpha=.3)
        self.canvas.draw_idle()


if __name__ == "__main__":
    App().mainloop()
