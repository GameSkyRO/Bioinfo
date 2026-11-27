"""
Motif scanner (PSSM / log-likelihood) - simple Tkinter + matplotlib GUI.

From a set of aligned example motifs (all the same length L) the app builds:
  1. count matrix          N[b][j]  = how many examples have base b at column j
  2. relative frequencies  F[b][j]  = N[b][j] / (number of examples)
  3. weight matrix         W[b][j]  = F[b][j] / p(b)        p(b) = 0.25
  4. log-likelihood matrix LL[b][j] = ln(W[b][j])
                           ln(0) = -inf  ->  replaced by a penalty (-20 default)

Then a window of length L slides over every sequence of a FASTA file
(step 1). The score of a window is the sum of LL[base][column] over its
columns. The list of scores along the sequence is the "signal", drawn as a
line chart; windows scoring above the threshold are reported as hits.

"Lab-notes rounding" reproduces the hand computation from class:
  F = count * trunc2(1/n)   (1/7 -> 0.14, so 4/7 -> 0.56)
  LL = trunc2(ln(F / 0.25)) (0.806 -> 0.80, -0.579 -> -0.57)
With it on, AGTCAATGGCT scores -19.16 and GTCAATGGCTA scores -18.88.
"""

import math
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

BASES = "ACGT"
BACKGROUND = {b: 0.25 for b in BASES}
DEFAULT_PENALTY = -20.0

DEFAULT_SEQ = "AGTCAATGGCTAAGCCATTA"
DEFAULT_MOTIFS = """ATTCCGAAGTG
TACGCAATCGA
CGTGCTTACAG
GTAATCTGAGC
TGATCAGGTCA
GACCTAAGGAT
TCGATATGCCG"""


# --------------------------------------------------------------------------- #
#  Core functions
# --------------------------------------------------------------------------- #
def trunc2(x):
    """Cut to 2 decimals (towards zero), like writing 0.806 as 0.80."""
    return math.trunc(x * 100) / 100


def parse_motifs(text):
    motifs = [line.strip().upper() for line in text.splitlines() if line.strip()]
    if not motifs:
        raise ValueError("No example motifs given.")
    L = len(motifs[0])
    for m in motifs:
        if len(m) != L:
            raise ValueError(f"All motifs must have the same length ({L}); '{m}' has {len(m)}.")
        bad = set(m) - set(BASES)
        if bad:
            raise ValueError(f"Motif '{m}' contains invalid characters: {''.join(sorted(bad))}")
    return motifs


def count_matrix(motifs):
    L = len(motifs[0])
    counts = {b: [0] * L for b in BASES}
    for m in motifs:
        for j, base in enumerate(m):
            counts[base][j] += 1
    return counts


def frequency_matrix(counts, n, notes_rounding=False):
    unit = trunc2(1 / n) if notes_rounding else 1 / n
    return {b: [c * unit for c in row] for b, row in counts.items()}


def weight_matrix(freqs):
    return {b: [f / BACKGROUND[b] for f in row] for b, row in freqs.items()}


def log_likelihood_matrix(weights, penalty=DEFAULT_PENALTY, notes_rounding=False):
    ll = {}
    for b, row in weights.items():
        out = []
        for w in row:
            if w <= 0:
                out.append(penalty)            # ln(0) = -inf
            else:
                v = math.log(w)
                out.append(trunc2(v) if notes_rounding else v)
        ll[b] = out
    return ll


def window_score(window, ll):
    """Sum of LL[base][column]; None if the window has a non-ACGT base (e.g. N)."""
    total = 0.0
    for j, base in enumerate(window):
        if base not in ll:
            return None
        total += ll[base][j]
    return total


def scan(seq, ll, L):
    """Signal: list of (start position (0-based), window, score)."""
    seq = seq.upper()
    return [(i, seq[i:i + L], window_score(seq[i:i + L], ll))
            for i in range(len(seq) - L + 1)]


def read_fasta(path):
    records, name, parts = [], None, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(parts).upper()))
                name, parts = line[1:].strip() or f"seq{len(records) + 1}", []
            else:
                parts.append(line)
    if name is not None:
        records.append((name, "".join(parts).upper()))
    elif parts:                                # plain sequence file, no header
        records.append(("sequence", "".join(parts).upper()))
    return records


# --------------------------------------------------------------------------- #
#  GUI
# --------------------------------------------------------------------------- #
class ScannerApp(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Motif scanner - log-likelihood signal")
        self.geometry("1250x820")
        self.records = [("S", DEFAULT_SEQ)]
        self.ll = None
        self.L = 0
        self._build_ui()
        self.run()

    # ---- layout ---------------------------------------------------------- #
    def _build_ui(self):
        left = ttk.Frame(self, padding=8)
        left.pack(side=tk.LEFT, fill=tk.Y)

        ttk.Label(left, text="Example motifs (one per line, same length):").pack(anchor="w")
        self.motif_text = tk.Text(left, width=26, height=12, font=("Consolas", 11))
        self.motif_text.insert("1.0", DEFAULT_MOTIFS)
        self.motif_text.pack(fill=tk.X)

        ttk.Separator(left).pack(fill=tk.X, pady=6)
        ttk.Label(left, text="Sequence(s) to scan:").pack(anchor="w")
        ttk.Button(left, text="Load FASTA file...", command=self.load_fasta).pack(fill=tk.X, pady=2)
        self.file_lbl = ttk.Label(left, text="(using test sequence S)", foreground="gray",
                                  wraplength=220)
        self.file_lbl.pack(anchor="w")
        ttk.Label(left, text="or type one sequence:").pack(anchor="w", pady=(4, 0))
        self.seq_entry = ttk.Entry(left, width=30, font=("Consolas", 10))
        self.seq_entry.insert(0, DEFAULT_SEQ)
        self.seq_entry.pack(fill=tk.X)
        ttk.Button(left, text="Use typed sequence", command=self.use_typed).pack(fill=tk.X, pady=2)

        ttk.Label(left, text="Record:").pack(anchor="w", pady=(6, 0))
        self.record_var = tk.StringVar()
        self.record_box = ttk.Combobox(left, textvariable=self.record_var, state="readonly", width=30)
        self.record_box.pack(fill=tk.X)
        self.record_box.bind("<<ComboboxSelected>>", lambda e: self.draw_signal())

        ttk.Separator(left).pack(fill=tk.X, pady=6)
        opts = ttk.Frame(left)
        opts.pack(fill=tk.X)
        ttk.Label(opts, text="ln(0) penalty:").grid(row=0, column=0, sticky="w")
        self.penalty_var = tk.StringVar(value=str(DEFAULT_PENALTY))
        ttk.Entry(opts, textvariable=self.penalty_var, width=8).grid(row=0, column=1, sticky="w")
        ttk.Label(opts, text="Hit threshold:").grid(row=1, column=0, sticky="w")
        self.thr_var = tk.StringVar(value="0")
        ttk.Entry(opts, textvariable=self.thr_var, width=8).grid(row=1, column=1, sticky="w")
        self.notes_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(left, text="Lab-notes rounding (2 decimals)",
                        variable=self.notes_var).pack(anchor="w", pady=2)

        ttk.Button(left, text="Build matrices + scan", command=self.run).pack(fill=tk.X, pady=6)

        ttk.Label(left, text="Hits (score > threshold):").pack(anchor="w")
        self.hits = tk.Listbox(left, width=34, height=12, font=("Consolas", 9))
        self.hits.pack(fill=tk.BOTH, expand=True)

        # right side: notebook with chart + matrices
        nb = ttk.Notebook(self)
        nb.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=4, pady=4)

        chart_tab = ttk.Frame(nb)
        nb.add(chart_tab, text="Signal")
        self.fig = Figure(figsize=(9, 6), dpi=100)
        self.ax = self.fig.add_subplot(111)
        self.canvas = FigureCanvasTkAgg(self.fig, master=chart_tab)
        NavigationToolbar2Tk(self.canvas, chart_tab).update()
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)

        mat_tab = ttk.Frame(nb)
        nb.add(mat_tab, text="Matrices")
        self.mat_text = tk.Text(mat_tab, font=("Consolas", 10), wrap="none")
        sb = ttk.Scrollbar(mat_tab, command=self.mat_text.yview)
        self.mat_text.configure(yscrollcommand=sb.set)
        sb.pack(side=tk.RIGHT, fill=tk.Y)
        self.mat_text.pack(fill=tk.BOTH, expand=True)

        scores_tab = ttk.Frame(nb)
        nb.add(scores_tab, text="Window scores")
        self.score_text = tk.Text(scores_tab, font=("Consolas", 10), wrap="none")
        sb2 = ttk.Scrollbar(scores_tab, command=self.score_text.yview)
        self.score_text.configure(yscrollcommand=sb2.set)
        sb2.pack(side=tk.RIGHT, fill=tk.Y)
        self.score_text.pack(fill=tk.BOTH, expand=True)

    # ---- input ------------------------------------------------------------ #
    def load_fasta(self):
        path = filedialog.askopenfilename(
            filetypes=[("FASTA", "*.fa *.fasta *.fna *.txt"), ("All files", "*.*")])
        if not path:
            return
        try:
            recs = read_fasta(path)
        except OSError as e:
            messagebox.showerror("Error", str(e))
            return
        if not recs:
            messagebox.showerror("Error", "No sequences found in file.")
            return
        self.records = recs
        self.file_lbl.config(text=f"{path.split('/')[-1]}  ({len(recs)} sequences)")
        self.run()

    def use_typed(self):
        s = "".join(self.seq_entry.get().split()).upper()
        if not s:
            return
        self.records = [("typed", s)]
        self.file_lbl.config(text="(using typed sequence)")
        self.run()

    # ---- compute ---------------------------------------------------------- #
    def run(self):
        try:
            motifs = parse_motifs(self.motif_text.get("1.0", tk.END))
            penalty = float(self.penalty_var.get().replace(",", "."))
            float(self.thr_var.get().replace(",", "."))
        except ValueError as e:
            messagebox.showerror("Input error", str(e))
            return

        notes = self.notes_var.get()
        n, self.L = len(motifs), len(motifs[0])
        counts = count_matrix(motifs)
        freqs = frequency_matrix(counts, n, notes)
        weights = weight_matrix(freqs)
        self.ll = log_likelihood_matrix(weights, penalty, notes)

        self.show_matrices(n, counts, freqs, weights, self.ll)

        names = [f"{i + 1}. {name[:60]}  (len {len(seq)})"
                 for i, (name, seq) in enumerate(self.records)]
        self.record_box["values"] = names
        if self.record_box.current() < 0 or self.record_box.current() >= len(names):
            self.record_box.current(0)
        self.draw_signal()

    def show_matrices(self, n, counts, freqs, weights, ll):
        t = self.mat_text
        t.delete("1.0", tk.END)
        cols = "".join(f"{j + 1:>8}" for j in range(self.L))

        def block(title, mat, fmt):
            t.insert(tk.END, f"{title}\n     {cols}\n")
            for b in BASES:
                t.insert(tk.END, f"  {b}  " + "".join(fmt(v) for v in mat[b]) + "\n")
            t.insert(tk.END, "\n")

        block(f"1. Count matrix  ({n} examples, length {self.L})", counts, lambda v: f"{v:>8d}")
        block("2. Relative frequency matrix  F = count / n", freqs, lambda v: f"{v:>8.2f}")
        block("3. Weight matrix  W = F / 0.25", weights, lambda v: f"{v:>8.2f}")
        block("4. Log-likelihood matrix  LL = ln(W)   (ln(0) -> penalty)", ll,
              lambda v: f"{v:>8.2f}")

    def draw_signal(self):
        if self.ll is None or not self.records:
            return
        idx = max(self.record_box.current(), 0)
        name, seq = self.records[idx]
        thr = float(self.thr_var.get().replace(",", "."))
        signal = scan(seq, self.ll, self.L)

        # score table
        st = self.score_text
        st.delete("1.0", tk.END)
        st.insert(tk.END, f"{name}\n\n  pos  window{' ' * max(self.L - 6, 0)}   score\n")
        for i, w, s in signal:
            st.insert(tk.END, f"{i + 1:>5}  {w}  " + (f"{s:>8.2f}" if s is not None else "     n/a") + "\n")

        # hits list
        self.hits.delete(0, tk.END)
        hits = sorted([(s, i, w) for i, w, s in signal if s is not None and s > thr], reverse=True)
        for s, i, w in hits:
            self.hits.insert(tk.END, f"{i + 1:>6}  {w}  {s:7.2f}")
        if not hits:
            self.hits.insert(tk.END, "(none)")

        # chart
        ax = self.ax
        ax.clear()
        if not signal:
            ax.set_title(f"Sequence shorter than motif length ({self.L})")
            self.canvas.draw()
            return
        xs = [i + 1 for i, _, _ in signal]
        ys = [s if s is not None else float("nan") for _, _, s in signal]
        ax.plot(xs, ys, color="#1f6fb4", lw=1.4, marker="o" if len(xs) <= 200 else None,
                ms=4, label="window score (signal)")
        ax.axhline(thr, color="#c0392b", ls="--", lw=1, label=f"threshold = {thr:g}")
        for s, i, w in hits[:50]:
            ax.plot(i + 1, s, "o", color="#c0392b", ms=7)
        valid = [(y, x) for x, y in zip(xs, ys) if not math.isnan(y)]
        if valid:
            best_y, best_x = max(valid)
            ax.annotate(f"max {best_y:.2f}\n@{best_x}", (best_x, best_y),
                        textcoords="offset points", xytext=(8, 8), fontsize=9)
        ax.set_xlabel("window start position (1-based)")
        ax.set_ylabel("log-likelihood score")
        ax.set_title(f"{name[:70]}  -  motif length {self.L}, {len(signal)} windows, {len(hits)} hits")
        ax.grid(alpha=0.3)
        ax.legend(loc="lower right")
        self.fig.tight_layout()
        self.canvas.draw()


if __name__ == "__main__":
    ScannerApp().mainloop()
