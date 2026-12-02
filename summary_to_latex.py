"""
summary_to_latex.py
===================

Reads the 'Summary' sheet of a workbook written by run_experiments.py and
writes it as a LaTeX table (booktabs).

    python summary_to_latex.py alpha_benchmark_torus_....xlsx
    python summary_to_latex.py results.xlsx -o table.tex --unit ms --standalone

Note on formula values: the Summary sheet holds live Excel formulas. A file
that has been opened and saved in Excel/LibreOffice stores their computed
values, and those are used. A file straight out of run_experiments.py has no
stored values yet; in that case the same statistics (successful runs only,
mean, sample standard deviation with n-1) are recomputed from the 'Runs'
sheet, and the .tex file says so in a comment.

Columns (choose with --columns, comma separated, in the order you want):
  n          number of points
  ambient    ambient dimension
  r          maximum radius r_max of the filtration
  runs       number of successful runs
  time       mean +- std of the alpha complex time
  compute    mean +- std of the computation alone (C++ results: without reading)
  vertices   mean number of vertices
  edges      mean number of edges
  triangles  mean number of triangles
  dimK       mean number of K-simplices, e.g. dim3 (also: tetrahedra = dim3)
             (columns dim3, dim4, .. are added by default when computed)
  degree     mean max neighbour count (Cech graph)
  qps        mean number of QPs solved
  iters      mean active-set iterations per QP
"""

from __future__ import annotations

import argparse
import math
import os
import sys

try:
    from openpyxl import load_workbook
except ImportError:
    sys.exit("openpyxl is required:  pip install openpyxl")

# Columns used when --columns is not given.
DEFAULT_COLUMNS = "n,ambient,r,runs,time,edges,triangles"

# key -> (Summary header, LaTeX header, kind)
# Every selectable column: key -> (header in the Summary sheet, LaTeX
# header, formatting kind). In LaTeX headers, {unit} is filled in with s or
# ms, so literal braces must be doubled ({{ }}) for str.format.
COLUMNS = {
    "n": ("n_points", "$n$", "int"),
    "ambient": ("ambient_dim", "ambient dim.", "int"),
    "r": ("max_radius_r", "$r_{{\\max}}$", "float"),   # braces doubled for .format
    "runs": ("successful_runs", "runs", "int"),
    "time": ("mean_alpha_complex_time_s", "time ({unit})", "time"),
    "compute": ("mean_compute_time_s", "compute time ({unit})", "time"),
    "vertices": ("mean_n_vertices", "\\#vertices", "count"),
    "edges": ("mean_n_edges", "\\#edges", "count"),
    "triangles": ("mean_n_triangles", "\\#triangles", "count"),
    "degree": ("mean_max_cech_degree", "max degree", "count"),
    "qps": ("mean_QPs_total", "\\#QPs", "count"),
    "iters": ("mean_iterations_per_QP", "iter./QP", "float2"),
}
# The std column is shown together with the mean in the 'time' column.
STD_HEADER = "std_alpha_complex_time_s"


def col_spec(key):
    """(Summary header, LaTeX header, kind) of a column key; keys dimK (and
    'tetrahedra' = dim3) give the mean number of K-simplices."""
    if key in COLUMNS:
        return COLUMNS[key]
    if key == "tetrahedra":
        return ("mean_n_simplices_dim3", "\\#tetrahedra", "count")
    if key.startswith("dim") and key[3:].isdigit():
        k = int(key[3:])
        base = {0: "vertices", 1: "edges", 2: "triangles"}
        if k in base:
            return COLUMNS[base[k]]
        return (f"mean_n_simplices_dim{k}", f"\\#{k}-simplices", "count")
    raise KeyError(key)
UNIT_FACTOR = {"s": 1.0, "ms": 1e3}


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------
# All rows of a worksheet as tuples: (header row, data rows).
def _sheet_rows(ws):
    rows = list(ws.iter_rows(values_only=True))
    header = [h for h in rows[0]]
    return header, rows[1:]


# Read the Summary sheet. data_only=True asks openpyxl for the VALUES
# Excel/LibreOffice stored for each formula (not the formula text). A
# workbook straight from run_experiments.py has never been opened in Excel,
# so those values are missing: then we recompute from the Runs sheet.
def read_summary(path):
    """Returns (list of row dicts keyed by Summary headers, source string)."""
    wb = load_workbook(path, data_only=True, read_only=True)
    if "Summary" not in wb.sheetnames or "Runs" not in wb.sheetnames:
        sys.exit(f"{path}: expected sheets 'Summary' and 'Runs' "
                 "(a workbook written by run_experiments.py)")
    header, rows = _sheet_rows(wb["Summary"])
    data = []
    for r in rows:
        if not isinstance(r[0], (int, float)):   # stop at the note line / blanks
            continue
        d = dict(zip(header, r))
        if "radius_r" in d and "max_radius_r" not in d:   # older workbooks
            d["max_radius_r"] = d["radius_r"]
        data.append(d)
    # Are the formula values present? (Configurations with 0 successful runs
    # legitimately have an empty mean.)
    cached = all(d.get("mean_alpha_complex_time_s") not in (None, "")
                 or d.get("successful_runs") == 0 for d in data)
    if data and cached and data[0].get("successful_runs") is not None:
        return data, "Summary sheet (values stored by Excel/LibreOffice)"
    return recompute_from_runs(wb, data), (
        "recomputed from the Runs sheet (Summary formulas had no stored values)")


# Mean of a list, or None for an empty list.
def _mean(xs):
    return sum(xs) / len(xs) if xs else None


# Python version of the Summary formulas, computed from the raw Runs rows.
def recompute_from_runs(wb, summary_rows):
    """Same definitions as the Summary formulas: successful runs only, mean,
    sample standard deviation (n-1), 'n/a' for fewer than 2 runs."""
    header, rows = _sheet_rows(wb["Runs"])
    runs = [dict(zip(header, r)) for r in rows if r and r[0] is not None]
    by_cfg = {}
    for r in runs:
        if r.get("status") == "ok":
            by_cfg.setdefault(r["config_id"], []).append(r)
    configs = {}
    for r in runs:                               # keep every config, even failed ones
        configs.setdefault(r["config_id"], r)
    out = []
    # One output row per configuration, in config_id order (= Summary order).
    for cid in sorted(configs):
        first = configs[cid]
        ok = by_cfg.get(cid, [])
        def mean_std(col):
            v = [r[col] for r in ok if r.get(col) is not None]
            mu = _mean(v)
            return mu, (math.sqrt(sum((x - mu) ** 2 for x in v) / (len(v) - 1))
                        if len(v) > 1 else "n/a")
        m, sd = mean_std("alpha_complex_time_s")
        cm, csd = mean_std("compute_time_s") if "compute_time_s" in header else (None, "n/a")
        qcols = [h for h in header if h and h.startswith("QPs_")
                 and h not in ("QPs_total", "QPs_rejected", "QPs_failed")]
        qps = [sum(r[h] for h in qcols if r.get(h) is not None) for r in ok]
        higher = {h: _mean([r[h] for r in ok if r.get(h) is not None])
                  for h in header if h and h.startswith("n_simplices_dim")}
        its = [r["active_set_iterations"] / q for r, q in zip(ok, qps) if q]
        out.append({
            "config_id": cid, "n_points": first["n_points"],
            "ambient_dim": first["ambient_dim"],
            "max_radius_r": first.get("max_radius_r", first.get("radius_r")),
            "successful_runs": len(ok),
            "mean_alpha_complex_time_s": m, STD_HEADER: sd,
            "mean_compute_time_s": cm, "std_compute_time_s": csd,
            "mean_n_vertices": _mean([r["n_vertices"] for r in ok]),
            "mean_n_edges": _mean([r["n_edges"] for r in ok]),
            "mean_n_triangles": _mean([r["n_triangles"] for r in ok]),
            "mean_max_cech_degree": _mean([r["max_cech_degree"] for r in ok]),
            "mean_QPs_total": _mean(qps),
            "mean_iterations_per_QP": _mean(its),
            **{"mean_" + h: v for h, v in higher.items()},
        })
    return out


# Inputs sheet as {label: value} (used for the shape and solver names).
def read_inputs(path):
    wb = load_workbook(path, data_only=True, read_only=True)
    info = {}
    if "Inputs" in wb.sheetnames:
        for r in wb["Inputs"].iter_rows(min_row=5, values_only=True):
            if r and r[0]:
                info[str(r[0])] = r[1]
    return info


# ---------------------------------------------------------------------------
# Formatting
# ---------------------------------------------------------------------------
# Escape characters that have a special meaning in LaTeX.
def tex_escape(s):
    rep = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$",
           "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
           "~": r"\textasciitilde{}", "^": r"\textasciicircum{}"}
    return "".join(rep.get(c, c) for c in str(s))


# Integer with LaTeX thousands separator: 12345 -> 12{,}345; '--' if empty.
def fmt_int(x):
    return "--" if x in (None, "") else f"{int(round(x)):,}".replace(",", "{,}")


# '$mean \pm std$' (or just the mean when the std is 'n/a', i.e. 1 run).
# factor converts seconds to the chosen unit.
def fmt_time(m, sd, digits, factor):
    if m in (None, ""):
        return "--"
    m *= factor
    if isinstance(sd, (int, float)):
        return f"${m:.{digits}f} \\pm {sd * factor:.{digits}f}$"
    return f"${m:.{digits}f}$"


# Format one table cell according to the column's kind.
def fmt_cell(key, row, digits, factor):
    head, _, kind = col_spec(key)
    v = row.get(head)
    if kind == "time":                     # mean +- std (std column: mean_ -> std_)
        return fmt_time(v, row.get("std_" + head[len("mean_"):]), digits, factor)
    if v in (None, ""):
        return "--"
    if kind == "int" or kind == "count":
        return fmt_int(v)
    if kind == "float2":
        return f"{v:.2f}"
    if isinstance(v, str):
        return "$\\infty$" if v.strip().lower() in ("inf", "infinity") else tex_escape(v)
    return "$\\infty$" if math.isinf(v) else f"{v:g}"


# Assemble the LaTeX table (booktabs style): header, one line per Summary
# row, a \midrule whenever the (ambient dim, r_max) group changes, caption
# and label; optionally wrapped in a full document.
def to_latex(rows, cols, digits, unit, caption, label, source, separators,
             standalone, shape_note, solver_note=""):
    factor = UNIT_FACTOR[unit]
    # Numbers right-aligned; the 'mean +- std' column left-aligned.
    align = "".join("l" if c == "time" else "r" for c in cols)
    head = " & ".join(col_spec(c)[1].format(unit=unit) for c in cols)
    lines = []
    if standalone:
        lines += [r"\documentclass{article}", r"\usepackage{booktabs}",
                  r"\begin{document}", ""]
    lines += [f"% Generated by summary_to_latex.py; source: {source}.",
              "% time = alpha complex up to triangles (single timer, point generation "
              "excluded): mean +- sample std over successful runs.",
              r"\begin{table}[ht]", r"\centering",
              f"\\begin{{tabular}}{{{align}}}", r"\toprule", head + r" \\", r"\midrule"]
    prev = None
    for row in rows:
        group = (row.get("ambient_dim"), row.get("max_radius_r"))
        if separators and prev is not None and group != prev:
            lines.append(r"\midrule")
        prev = group
        lines.append(" & ".join(fmt_cell(c, row, digits, factor) for c in cols) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    qp = "dual active-set QP" + (f", {solver_note}" if solver_note else "")
    cap = caption or (f"Runtime of the alpha filtration up to triangles, for all radii up to $r_{{\\max}}$ ({qp})"
                      + (f" on {shape_note}" if shape_note else "")
                      + f": mean $\\pm$ sample standard deviation over the runs, in {unit}; "
                      "simplex counts are means over the runs.")
    lines.append(f"\\caption{{{cap}}}")
    if label:
        lines.append(f"\\label{{{label}}}")
    lines.append(r"\end{table}")
    if standalone:
        lines += ["", r"\end{document}"]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Command line: parse options, read the workbook, write and print the .tex.
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("xlsx", help="workbook written by run_experiments.py")
    ap.add_argument("-o", "--output", help="output .tex (default: <xlsx name>_summary.tex)")
    ap.add_argument("--columns", default=DEFAULT_COLUMNS,
                    help=f"comma-separated column keys (default: {DEFAULT_COLUMNS})")
    ap.add_argument("--unit", choices=["s", "ms"], default="s", help="time unit")
    ap.add_argument("--digits", type=int, default=4, help="decimals for times")
    ap.add_argument("--caption", help="table caption (default: generated)")
    ap.add_argument("--label", default="tab:alpha-benchmark", help="LaTeX label")
    ap.add_argument("--no-separators", action="store_true",
                    help="no \\midrule between (ambient dim, r) groups")
    ap.add_argument("--standalone", action="store_true",
                    help="wrap in a compilable \\documentclass{article} document")
    args = ap.parse_args()

    rows, source = read_summary(args.xlsx)
    if not rows:
        sys.exit("the Summary sheet has no rows")
    cols = [c.strip() for c in args.columns.split(",") if c.strip()]
    if args.columns == DEFAULT_COLUMNS:          # add computed dimensions >= 3
        k = 3
        while f"mean_n_simplices_dim{k}" in rows[0]:
            cols.append(f"dim{k}")
            k += 1
    bad = []
    for c in cols:
        try:
            col_spec(c)
        except KeyError:
            bad.append(c)
    if bad:
        sys.exit(f"unknown column(s) {bad}; choose from {list(COLUMNS)} or dimK")
    info = read_inputs(args.xlsx)
    shape = info.get("Shape (tadasets function)")
    shape_note = f"\\texttt{{tadasets.{tex_escape(shape)}}}" if shape else ""
    solver = info.get("Dual QP solver")
    solver_note = {"daqp": "DAQP solver", "native": "native solver"}.get(solver, "")
    if str(info.get("Implementation", "")).startswith("C++") and solver_note:
        solver_note += ", C++ implementation"

    tex = to_latex(rows, cols, args.digits, args.unit, args.caption, args.label,
                   source, not args.no_separators, args.standalone, shape_note,
                   solver_note)
    out = args.output or os.path.splitext(args.xlsx)[0] + "_summary.tex"
    with open(out, "w") as fh:
        fh.write(tex)
    print(tex)
    print(f"% written to {os.path.abspath(out)}  [{source}]", file=sys.stderr)


if __name__ == "__main__":
    main()
