r"""
results_to_latex.py
===================

Collects the summary Excel files written by run_all_experiments.sh (any names,
any number, e.g. one per algorithm and input type) and writes LaTeX tables in
the SoCG / LIPIcs style (booktabs, captions above, at most the text width):

  * one table per input type (shape + parameters, e.g. 2-sphere with noise
    0.05), with a block of rows per ambient dimension and, in each block, one
    row per algorithm; columns = increasing number of points;
  * every value is the MEAN over the runs of that size (e.g. 5 point clouds);
  * 10m+  : the time limit was reached (dagger: only some of the runs reached it)
  * OOM   : the program ran out of memory (from its error message, e.g. bad_alloc)
  * --    : not run, because the limit was reached on fewer points
  * best (smallest) value of each column of a block in bold;
  * all tables twice: running time (the code's own time_s) and peak memory;
  * no box and no command needed in the preamble (only booktabs): each table
    is a plain tabular in a table environment; its font size (9 pt, as LIPIcs'
    \small, or smaller for wide tables so that they fit the text width) is set
    in its column declarations, because LIPIcs overrides any size command given
    before a tabular.

    python results_to_latex.py FOLDER_WITH_XLSX [-o results_tables.tex]
                               [--body-only]

By default the output is a standalone document (compile it with pdflatex);
the block marked PART 2 and the table environments are what goes into the
paper. --body-only writes only the tables (to \input into the paper).
The alphadual row is the half-diameter runs (half_diameter: alpha filtration up
to r = D/2); alphadual runs with another radius in the files are ignored.
"""

from __future__ import annotations

import argparse
import glob
import math
import os
import re
import sys
import warnings

import pandas as pd

# algorithm in the Excel files -> row label (plain text, no macro) ; order of the rows
ROWS = [("velocech", "velocech"), ("gudhi", "GUDHI alpha"), ("gudhi_cech", r"GUDHI \v{C}ech"),
        ("half_diameter", "alphadual")]          # a row appears only if the files contain such runs


def read_runs(folder):
    files = [f for f in sorted(glob.glob(os.path.join(folder, "*.xlsx")))
             if not os.path.basename(f).startswith("~$")]
    if not files:
        sys.exit(f"no .xlsx files in {folder}")
    frames, settings = [], {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for f in files:
            try:
                r = pd.read_excel(f, "Runs")
            except Exception as e:  # noqa: BLE001
                print(f"  skipping {os.path.basename(f)}: no Runs sheet ({e})")
                continue
            r["source_file"] = os.path.basename(f)
            frames.append(r)
            try:
                s = pd.read_excel(f, "Settings", header=None).iloc[3:, :2].dropna()
                for k, v in zip(s[0], s[1]):
                    settings.setdefault(k, set()).add(str(v))
            except Exception:  # noqa: BLE001
                pass
    runs = pd.concat(frames, ignore_index=True)
    runs = runs[runs.input_group.notna() & runs.n_points.notna()].copy()
    runs["input_type"] = runs.input_group.str.split(" | ", regex=False).str[0]
    runs["n_points"] = runs.n_points.astype(int)
    runs["ambient_dim"] = runs.ambient_dim.astype(int)
    return runs, settings, len(files)


def type_name(t):
    """'2sphere d=2;r=1;noise=0.05' -> ('2-sphere', 'noise 0.05', sort key)."""
    shape, _, params = t.partition(" ")
    p = dict(kv.split("=", 1) for kv in params.split(";") if "=" in kv)
    m = re.match(r"^(\d+)sphere$", shape)
    if m:
        name, key = f"{m.group(1)}-sphere", (0, int(m.group(1)))
    elif shape == "swiss_roll":
        name, key = "Swiss roll", (1, 0)
    elif shape == "torus":
        name, key = "Torus", (2, 0)
    else:
        name, key = shape, (3, 0)
    desc = f"noise {p['noise']}" if "noise" in p else ""
    return name, desc, key, shape


def fmt_time(v):
    if v < 0.1:
        return f"{v:.3f}"
    if v < 10:
        return f"{v:.2f}"
    if v < 1000:
        return f"{v:.1f}"
    return f"{v:.0f}"


def fmt_mem(v):
    return f"{v:.1f}" if v < 100 else f"{v:.0f}"


# error messages that mean "out of memory"
OOM_PATTERNS = re.compile(r"bad_alloc|out of memory|MemoryError|cannot allocate memory|"
                          r"not enough memory|insufficient memory", re.IGNORECASE)


def is_oom(group):
    """Runs that failed because they ran out of memory (from their error message)."""
    if "message" not in group:
        return pd.Series(False, index=group.index)
    return (group.status == "error") & group.message.fillna("").astype(str).str.contains(OOM_PATTERNS)


def cell(group, value_col):
    """(text, numeric value or None) for the runs of one algorithm and size."""
    st = group.status.value_counts().to_dict()
    n_ok, n_to, n_skip = st.get("ok", 0), st.get("timeout", 0), st.get("skipped", 0)
    n_err = len(group) - n_ok - n_to - n_skip
    n_oom = int(is_oom(group).sum())
    if n_oom:                    # out of memory (dagger: only some of the runs)
        return ("OOM" + (r"$^\dagger$" if n_ok else ""), None)
    if n_to:
        return ("10m+" + (r"$^\dagger$" if n_ok else ""), None)
    if n_ok and not n_err and not n_skip:
        v = group.loc[group.status == "ok", value_col].mean()
        return (None, float(v))
    if n_skip == len(group):
        return ("--", None)
    if n_err == len(group):
        return ("error", None)
    if n_ok:                     # a few runs failed or were skipped: mean of the others
        v = group.loc[group.status == "ok", value_col].mean()
        return (None, float(v))
    return ("--", None)


# Approximate glyph widths (in em) of Latin Modern, to estimate a table's width
# and choose its font size so that it fits the text width WITHOUT a box.
_W = {**{c: 0.5 for c in "0123456789"}, ".": 0.278, "+": 0.778, "m": 0.833, "-": 0.333,
      "K": 0.778, " ": 0.333}
_WB = {**{c: 0.575 for c in "0123456789"}, ".": 0.319}


def _cell_em(text):
    bold = text.startswith(r"\textbf{")
    t = re.sub(r"\\textbf\{(.*)\}", r"\1", text).replace(r"$^\dagger$", "")
    t = re.sub(r"\\multirow\{[^}]*\}\{[^}]*\}\{(.*)\}", r"\1", t).replace("--", "-")
    w = sum((_WB if bold else _W).get(c, 0.55) for c in t)
    return w + (0.35 if r"$^\dagger$" in text else 0)


def table_width_em(lines, tabcolsep_em):
    """Estimated width (em) of the tabular: sum over columns of the widest cell."""
    widths = {}
    for ln in lines:
        if not ln.endswith(r"\\") or ln.startswith(r"\multicolumn"):
            continue
        for j, c in enumerate(x.strip() for x in ln[:-2].split("&")):
            widths[j] = max(widths.get(j, 0), _cell_em(c))
    return sum(widths.values()) + 2 * tabcolsep_em * len(widths)


def build_table(runs, itype, rows, quantity):
    value_col, fmt = ("time_s", fmt_time) if quantity == "time" else ("peak_memory_mb", fmt_mem)
    sub = runs[runs.input_type == itype]
    dims = sorted(sub.ambient_dim.unique())
    sizes = sorted(sub.n_points.unique())
    grid = {}                    # (dim, algo, n) -> (text, value)
    for (d, a, n), g in sub.groupby(["ambient_dim", "algorithm", "n_points"]):
        grid[(d, a, n)] = cell(g, value_col)
    # drop trailing sizes where no algorithm, in no dimension, has anything but "--"
    def informative(n):
        return any(grid.get((d, a, n), ("--", None))[0] not in ("--",)
                   for d in dims for a, _ in rows if (d, a, n) in grid)
    while sizes and not informative(sizes[-1]):
        sizes.pop()
    ncol = len(sizes) + 2                    # Dim. + Algorithm + one column per size
    lines = []
    head = " & ".join(["Dim.", "Algorithm"] + [f"{n // 1000}K" if n % 1000 == 0 else f"{n / 1000:g}K"
                                       for n in sizes]) + r" \\"
    lines += [r"\toprule",
              rf"\multicolumn{{2}}{{>{{\resultsfs}}c}}{{ }} & \multicolumn{{{len(sizes)}}}{{>{{\resultsfs}}c}}{{Number of points}} \\",
              rf"\cmidrule(l{{3pt}}r{{3pt}}){{3-{ncol}}}", head]
    for d in dims:
        present = [(a, lab) for a, lab in rows if any((d, a, n) in grid for n in sizes)]
        if not present:
            continue
        lines.append(r"\midrule")
        # best per column (smallest value; ties all bold)
        best = {}
        for n in sizes:
            vals = [grid[(d, a, n)][1] for a, _ in present
                    if (d, a, n) in grid and grid[(d, a, n)][1] is not None]
            if vals:
                best[n] = fmt(min(vals))
        for k, (a, lab) in enumerate(present):
            cells = []
            for n in sizes:
                if (d, a, n) not in grid:
                    cells.append("")
                    continue
                text, v = grid[(d, a, n)]
                if v is None:
                    cells.append(text)
                else:
                    s = fmt(v)
                    cells.append(rf"\textbf{{{s}}}" if best.get(n) == s else s)
            dim = rf"\multirow{{{len(present)}}}{{*}}{{{d}}}" if k == 0 else ""   # ambient dimension
            lines.append(f"{dim} & {lab} & " + " & ".join(cells) + r" \\")
    lines.append(r"\bottomrule")
    return "\n".join(lines), ncol


PREAMBLE = r"""% ===========================================================================
% results_tables.tex -- experiment results as LaTeX tables (SoCG / LIPIcs),
% generated by results_to_latex.py from %%NFILES%% summary Excel files.
% Compile with pdflatex. For the paper: \usepackage{booktabs} (and multirow,
% which LIPIcs already loads) in its preamble, then copy any table environment (\begin{table} ... \end{table})
% separately, between paragraphs. Each table is self-contained: no box, no
% custom commands; its font size is chosen so that it fits the text width.
% ===========================================================================
\documentclass[a4paper]{article}

% ----------------------------- PART 1: LIPIcs-like page (do not copy) -----
\usepackage[a4paper,textwidth=140mm,textheight=222mm,centering]{geometry}
\usepackage[T1]{fontenc}
\usepackage{textcomp}
\IfFileExists{lmodern.sty}{\usepackage{lmodern}}{}
\usepackage{amssymb}
\usepackage{amsmath}
\usepackage{xcolor}
\usepackage{array}
\makeatletter
\renewcommand\normalsize{\@setfontsize\normalsize\@xpt{13}}
\renewcommand\small{\@setfontsize\small\@ixpt{11.5}}
\renewcommand\footnotesize{\@setfontsize\footnotesize{8.5}{9.5}}
\makeatother
\normalsize
\usepackage[labelsep=space,singlelinecheck=false,font={up,small},labelfont={sf,bf}]{caption}
\DeclareCaptionLabelFormat{boxed}{\kern0.05em{\color[rgb]{0.99,0.78,0.07}\rule{0.73em}{0.73em}}\hspace*{0.67em}\bothIfFirst{#1}{~}#2}
\captionsetup{labelformat=boxed}
\captionsetup[table]{position=top}
\usepackage[hidelinks]{hyperref}
\usepackage{placeins}

% ----------------------------- PART 2: COPY INTO THE PAPER'S PREAMBLE -----
\usepackage{booktabs}
\usepackage{multirow}      % (lipics-v2021 already loads it)
% ---------------------------------------------------------------------------

\begin{document}
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", help="folder with the summary .xlsx files")
    ap.add_argument("-o", "--output", default="results_tables.tex")
    ap.add_argument("--body-only", action="store_true", help="write only the tables")
    args = ap.parse_args()

    runs, settings, nfiles = read_runs(args.folder)
    rows = ROWS
    types = sorted(runs.input_type.unique(), key=lambda t: type_name(t)[2])
    tl = ", ".join(sorted(settings.get("time_limit_s", {"600"})))
    tl_min = (f"{float(tl) / 60:g} minutes" if "," not in tl else f"{tl} s")
    thr = ", ".join(sorted(settings.get("velocech_threads", {"?"})))

    any_oom = bool(is_oom(runs).any())
    has_cech = bool((runs.algorithm == "gudhi_cech").any())
    cech_r = ", ".join(sorted(v for v in settings.get("cech_r", set()) if v and v != "nan")) or "?"
    out = []
    if not args.body_only:
        out.append(PREAMBLE.replace("%%NFILES%%", str(nfiles)))
    first_label = {}
    for quantity, qname, unit in (("time", "Running time", "s"), ("mem", "Peak memory", "MB")):
        if not args.body_only:
            out.append(rf"\section*{{{qname} ({unit})}}")
        for i, t in enumerate(types):
            name, desc, _, shape = type_name(t)
            label = f"tab:{quantity}-{re.sub(r'[^a-z0-9]+', '', shape.lower())}"
            body, ncol = build_table(runs, t, rows, quantity)
            what = (f"{qname} ({unit}; the code's own measurement, reading excluded)" if quantity == "time"
                    else f"{qname} ({unit}; measured from outside the program)")
            if quantity not in first_label:
                first_label[quantity] = label
                legend = (f" Mean over the 5 point clouds of each size. Time limit {tl_min}: "
                          + (r"10m+ = time limit reached, OOM = out of memory ($^\dagger$: by some of "
                             r"the 5 runs); -- = not run, because a smaller input reached a limit. "
                             if any_oom else
                             r"10m+ = limit reached ($^\dagger$: by some of the 5 runs); "
                             r"-- = not run, because the limit was reached on fewer points. ")
                          + r"Dim.: ambient dimension. "
                          r"Best of each column in bold. velocech: complete \v{C}ech $H_1$ barcode, "
                          f"{'all cores' if thr == 'all' else thr + ' thread(s)'}; "
                          r"GUDHI alpha: complete alpha filtration ($r=\infty$, precision safe); "
                          + (rf"GUDHI \v{{C}}ech: \v{{C}}ech complex up to $r = {cech_r}$ (precision safe); "
                             if has_cech else "")
                          + 
                          r"alphadual: alpha filtration up to $r = D/2$ ($D$ = diameter of the point cloud), "
                          r"time including the diameter. Maximum simplex dimension 2.")
                if quantity == "mem":
                    legend = (" Mean over the 5 point clouds of each size; notation as in "
                              rf"Table~\ref{{{first_label['time']}}}.")
            else:
                legend = rf" Notation as in Table~\ref{{{first_label[quantity]}}}."
            # Font size, set INSIDE every column (>{...}): LIPIcs starts every
            # table cell with \small (9 pt) and overrides a size command given
            # before the tabular, so the size must be in the column declarations.
            # The largest size (9 pt = LIPIcs' \small, down to 6.5 pt; tighter
            # column spacing first) whose estimated width fits the text width
            # (140 mm = 398 pt). No box, no command needed in the preamble.
            textwidth_pt = 398.0
            fs, sep = 6.5, 2.0
            for pt, sp in ((9, 3.0), (8.5, 3.0), (8, 3.0), (7.5, 3.0), (7.5, 2.0), (7, 3.0),
                           (7, 2.0), (6.5, 2.0)):
                if table_width_em(body.splitlines(), sp / pt) * pt <= 0.88 * textwidth_pt:
                    fs, sep = pt, sp
                    break
            bs = round(fs * 1.2, 1)
            colspec = ">{\\resultsfs}c>{\\resultsfs}l" + ">{\\resultsfs}r" * (ncol - 2)
            out.append(rf"""
\begin{{table}}[ht]
\caption{{{what} on the {name.lower() if not name[0].isdigit() else name}{f' ({desc})' if desc else ''}, for increasing numbers of points and each ambient dimension (Dim.).{legend}}}
\label{{{label}}}
\centering\setlength{{\tabcolsep}}{{{sep:g}pt}}%
\def\resultsfs{{\fontsize{{{fs:g}}}{{{bs:g}}}\selectfont}}% table font size ({fs:g} pt), set in every column
\begin{{tabular}}{{{colspec}}}
{body}
\end{{tabular}}
\end{{table}}""")
            if not args.body_only:
                out.append(r"\FloatBarrier")
        if not args.body_only:
            out.append(r"\clearpage")
    if not args.body_only:
        out.append(r"\end{document}")
    with open(args.output, "w", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")
    algos = runs.algorithm.value_counts().to_dict()
    print(f"{nfiles} files, {len(runs)} runs ({algos}); {len(types)} input types -> "
          f"{2 * len(types)} tables in {args.output}")


if __name__ == "__main__":
    main()
