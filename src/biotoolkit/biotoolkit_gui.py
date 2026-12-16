"""Bonus B: simple Tkinter GUI with four tabs: restriction map, GC plot, motif logo, permutation diagram.

No algorithm lives here: every number comes from the core modules, and the text under each
drawing is the real CLI / REPL output for the same inputs. Run: python -m biotoolkit.biotoolkit_gui
"""

import contextlib
import io
import sys

from biotoolkit import cli, lab1_dna, lab2_ops, lab5_motif_score, lab7_rearrangements
from biotoolkit.repl import Repl

try:
    import tkinter as tk
    from tkinter import ttk
except ImportError:  # the window needs tkinter, the helpers below do not
    tk = None

W = 900  # canvas width in pixels
COLORS = {"A": "green", "C": "blue", "G": "orange", "T": "red"}
SEQ = "ATGCGTACGTTAGCGAATTCGGATCCTTAGCGAATTCAAGGCCTTAGC"
MAX_LOGO_LEN = 12  # 60 px per column must fit in W
MAX_PERM = 12  # 34 px per cell must fit in W


def to_int(text, name, minimum=None):
    """Parse an entry field as an int, with a readable error instead of Python's."""
    try:
        value = int(text)
    except ValueError:
        raise ValueError(f"{name} must be a whole number, got {text!r}") from None
    if minimum is not None and value < minimum:
        raise ValueError(f"{name} must be at least {minimum}")
    return value


def check_dna(seq, what="DNA"):
    """Same rules as the CLI: non-empty, only A/C/G/T (the entry is upper-cased first)."""
    if not seq:
        raise ValueError(f"{what} is empty")
    bad = sorted(set(seq) - set("ACGT"))
    if bad:
        raise ValueError(f"{what} contains invalid characters: {' '.join(bad)} (only A, C, G, T allowed)")


def run_cli(*argv):
    """Run `toolkit <argv>` in-process and return what it printed; raise ValueError on error."""
    out, err = io.StringIO(), io.StringIO()
    try:
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = cli.main(list(argv))
    except SystemExit:  # argparse exits on bad arguments
        code = 1
    if code:
        raise ValueError(((err.getvalue() or out.getvalue()).strip().splitlines() or ["command failed"])[-1])
    return out.getvalue().strip()


def repl(*lines):
    """Run lines in a fresh REPL and return the transcript."""
    session = Repl()
    return "\n".join(f"biotoolkit> {line}\n{session.execute(line)}" for line in lines)


# Each action draws on the canvas `c` and returns the CLI / REPL text for the same inputs.
def restriction_map(v, c):
    seq, site = v["seq"].upper(), v["site"].upper()
    offset = to_int(v["offset"], "cut offset", 0)
    text = run_cli("digest", seq, "--enzyme", site, "--cut-offset", str(offset))  # validates everything
    scale, x = (W - 40) / len(seq), 20  # 1 bp = same number of pixels everywhere
    for i, piece in enumerate(p for p in lab2_ops.digest(seq, site, offset) if p):
        c.create_rectangle(x, 100, x + len(piece) * scale, 130, fill=("#2a78d6", "#86b6ef")[i % 2], outline="white")
        c.create_text(x + len(piece) * scale / 2, 145, text=f"{len(piece)} bp")
        x += len(piece) * scale
    for start in lab1_dna.find_sites(seq, site):  # start is 1-based; the cut is `offset` bases into the site
        cut = start - 1 + offset  # 0-based boundary between two bases
        c.create_line(20 + cut * scale, 85, 20 + cut * scale, 140, fill="red", width=2)
    c.create_text(20, 20, anchor="w", text=f"{len(seq)} bp, red line = cut in {site} (offset {offset})")
    return text


def gc_plot(v, c):
    seq = v["seq"].upper()
    check_dna(seq)
    window = to_int(v["window"], "window", 1)
    window = min(window, len(seq))
    text = repl(f"set seq = {seq!r}", "gc_content(seq)", f"most_gc_rich_window(seq, {window})")
    gc = [lab1_dna.gc_content(seq[i:i + window]) for i in range(len(seq) - window + 1)]
    gc = gc if len(gc) > 1 else gc * 2
    step = (W - 80) / (len(gc) - 1)
    best, _, _ = lab1_dna.most_gc_rich_window(seq, window)  # 0-based start of the richest window
    c.create_rectangle(40 + best * step, 30, 40 + best * step + max(step, 2), 230, fill="#fde7c8", outline="")
    points = [(40 + i * step, 230 - g * 200) for i, g in enumerate(gc)]
    c.create_line(40, 230, W - 40, 230)
    c.create_text(10, 230, text="0%")
    c.create_text(10, 30, text="100%")
    c.create_line(*[n for p in points for n in p], fill="blue", width=2)
    c.create_text(40, 10, anchor="w", text=f"GC content per window of {window} bp (x = window start; shaded = richest window, start {best + 1})")
    return text


def motif_logo(v, c):
    seqs, length = v["seqs"].upper().split(), to_int(v["length"], "length", 1)
    if length > MAX_LOGO_LEN:
        raise ValueError(f"the logo shows at most {MAX_LOGO_LEN} positions; use the CLI for longer motifs")
    text = run_cli("motif-search", "--seqs", *seqs, "-l", str(length))
    counts = lab5_motif_score.profile(lab5_motif_score.greedy_motif_search(seqs, length))
    for i in range(length):  # one column per motif position
        column = {base: counts[base][i] for base in "ACGT"}
        bits = lab5_motif_score.info_content(list(column.values()))
        y = 230
        for base, n in sorted(column.items(), key=lambda item: item[1]):
            if n:  # letter height = share of the column * information content (100 px per bit)
                h = n / sum(column.values()) * bits * 100
                c.create_rectangle(40 + i * 60, y - h, 90 + i * 60, y, fill=COLORS[base], outline="white")
                if h > 14:
                    c.create_text(65 + i * 60, y - h / 2, text=base, fill="white", font=("Arial", int(min(h * 0.6, 24)), "bold"))
                y -= h
        c.create_text(65 + i * 60, 245, text=str(i + 1))
    c.create_text(10, 30, text="2 bits")
    c.create_line(30, 30, 30, 230)
    return text


def permutation(v, c):
    perm = tuple(to_int(n, "permutation entry") for n in v["perm"].split())
    if not perm:
        raise ValueError("enter a permutation, e.g. 6 1 2 3 4 5")
    if len(perm) > MAX_PERM:
        raise ValueError(f"the diagram shows at most {MAX_PERM} elements; use the CLI for longer permutations")
    text = run_cli("reversals", *[str(n) for n in perm])
    rows = [("start", perm, None)]
    for (i, j), state in lab7_rearrangements.simple_reversal_sort(perm):
        rows.append((f"reverse({i},{j})", state, (i, j)))
    c.config(height=max(270, 12 + len(rows) * 34))  # grow the canvas so no row is cut off
    for r, (name, state, segment) in enumerate(rows):
        c.create_text(100, 20 + r * 34, anchor="e", text=name)
        for k, value in enumerate(state, start=1):  # blue = reversed segment, green = in final place
            fill = "#cde2fb" if segment and segment[0] <= k <= segment[1] else "white"
            c.create_rectangle(110 + k * 34, 6 + r * 34, 140 + k * 34, 34 + r * 34, fill=fill, outline="green" if value == k else "gray")
            c.create_text(125 + k * 34, 20 + r * 34, text=str(value))
    return text


def make_tab(notebook, title, fields, action):
    """A tab with entry fields, a Draw button, a canvas and the CLI / REPL text."""
    frame = ttk.Frame(notebook, padding=6)
    notebook.add(frame, text=title)
    row = ttk.Frame(frame)
    row.pack(fill="x")
    entries = {}
    for key, label, default, width in fields:
        ttk.Label(row, text=label).pack(side="left")
        entries[key] = ttk.Entry(row, width=width)
        entries[key].insert(0, default)
        entries[key].pack(side="left", padx=6)
    error = ttk.Label(frame, foreground="red")
    canvas = tk.Canvas(frame, width=W, height=270, bg="white")
    text = tk.Text(frame, height=12)

    def draw():
        canvas.delete("all")
        text.delete("1.0", "end")
        error.config(text="")
        try:
            result = action({key: entry.get().strip() for key, entry in entries.items()}, canvas)
        except Exception as problem:  # bad input is shown in red, the window keeps working
            error.config(text=str(problem))
            return
        text.insert("1.0", result)
        canvas.config(scrollregion=canvas.bbox("all"))

    ttk.Button(row, text="Draw", command=draw).pack(side="right")
    error.pack(anchor="w")
    canvas.pack()
    text.pack(fill="both", expand=True)


def main():
    if tk is None:
        print("Error: tkinter is not available in this Python installation.", file=sys.stderr)
        return 1
    root = tk.Tk()
    root.title("BioKit")
    notebook = ttk.Notebook(root)
    notebook.pack(fill="both", expand=True, padx=8, pady=8)
    make_tab(notebook, "Restriction map", [("seq", "DNA", SEQ, 50), ("site", "Site", "GAATTC", 10),
                                          ("offset", "Cut offset", "1", 3)], restriction_map)
    make_tab(notebook, "GC plot", [("seq", "DNA", SEQ, 50), ("window", "Window", "10", 5)], gc_plot)
    make_tab(notebook, "Motif logo", [("seqs", "Sequences", "ATGCGTACGTTAGCATC TTAGCATCGGATCCGAT GGATCGATCCGATTACG", 55),
                                      ("length", "Length", "4", 4)], motif_logo)
    make_tab(notebook, "Permutation", [("perm", "Permutation", "6 1 2 3 4 5", 20)], permutation)
    root.mainloop()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
