"""Write the key numbers and the tables of the report from the saved results.

Objective
    Keep the numbers in the LaTeX report identical to the analysis. The text never
    contains hand-copied values: it uses \\R{585}{SO}{dmean} etc., defined in
    generated/numbers.tex, which this script writes from the CSV files of the notebooks.

Inputs (from the project root)
    data/processed/regional/regional_summary.csv          notebook 02, section 2
    data/processed/regional/significance_sensitivity.csv  notebook 02, section 4
    If the regional summary is missing, the older data/processed/change/hs_regional_summary.csv
    of notebook 01 is used, and only the original keys and table are written.

Outputs (in --out, default report/generated)
    numbers.tex               \\R{scenario}{region}{key} values, see KEYS below
    regional_table.tex        Table "regional": mean, p90, p99 Hs, wind and significant area
    sensitivity_table.tex     Table "sensitivity": significant area for several thresholds

Keys: scenario 126 or 585; region GL, SO, NP, NA, NS, MED, TR, AR. Every signed key
    also exists with the suffix "abs" (magnitude for running text, "decreases by 0.20 m").
    hmean dmean dmeanpct     mean Hs: historical [m], change [m], change [%]
    hpnt dpnt dpntpct        90th percentile Hs
    hpnn dpnn dpnnpct        99th percentile Hs
    hamax damax damaxpct     mean annual maximum Hs
    wdmean wdmeanpct wdpntpct wdpnnpct wdamaxpct   wind speed U10 [m/s] and [%]
    tdmeanpct                mean peak period Tp [%]
    resp                     relative change of mean Hs divided by that of mean U10
    sig masked               significant and masked share of the region [% area]
    sighalf sigone sigonehalf sigtwo sigttest   significant share for k = 0.5, 1, 1.5, 2
                             and for the Welch t-test [% area]  (sigone = sig)

Usage:
    .venv/bin/python src/make_report_numbers.py              # writes into report/generated/
    .venv/bin/python src/make_report_numbers.py --out other/dir
Then upload the generated files to the generated/ folder of the Overleaf project.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCEN = {"SSP1-2.6": "126", "SSP5-8.5": "585"}
REGIONAL = ROOT / "data/processed/regional/regional_summary.csv"
SENSITIVITY = ROOT / "data/processed/regional/significance_sensitivity.csv"
OLD_CSV = ROOT / "data/processed/change/hs_regional_summary.csv"

# column of regional_summary.csv -> (key, decimals)
COLS = {
    "hs hist mean": ("hmean", 2), "hs dmean": ("dmean", 2), "hs dmean pct": ("dmeanpct", 1),
    "hs hist p90": ("hpnt", 2), "hs dp90": ("dpnt", 2), "hs dp90 pct": ("dpntpct", 1),
    "hs hist p99": ("hpnn", 2), "hs dp99": ("dpnn", 2), "hs dp99 pct": ("dpnnpct", 1),
    "hs hist amax": ("hamax", 2), "hs damax": ("damax", 2), "hs damax pct": ("damaxpct", 1),
    "wspd dmean": ("wdmean", 2), "wspd dmean pct": ("wdmeanpct", 1), "wspd dp90 pct": ("wdpntpct", 1),
    "wspd dp99 pct": ("wdpnnpct", 1), "wspd damax pct": ("wdamaxpct", 1),
    "tp dmean pct": ("tdmeanpct", 1),
    "hs sig pct": ("sig", 1), "masked pct": ("masked", 1),
}
SIGNED = {"dmean", "dmeanpct", "dpnt", "dpntpct", "dpnn", "dpnnpct", "damax", "damaxpct",
          "wdmean", "wdmeanpct", "wdpntpct", "wdpnnpct", "wdamaxpct", "tdmeanpct"}
SENS_COLS = {"k=0.5": "sighalf", "k=1": "sigone", "k=1.5": "sigonehalf", "k=2": "sigtwo",
             "t-test p<0.05": "sigttest"}
# original notebook-01 CSV, used only when the new one is missing
OLD_REGION = {"Global": "GL", "Southern Ocean": "SO", "Tropics": "TR", "North Pacific": "NP",
              "North Atlantic": "NA", "North Sea": "NS", "Arctic": "AR"}
OLD_COLS = {"hist mean [m]": "hs hist mean", "Δ mean [m]": "hs dmean", "Δ mean [%]": "hs dmean pct",
            "hist p99 [m]": "hs hist p99", "Δ p99 [m]": "hs dp99", "Δ p99 [%]": "hs dp99 pct",
            "significant [% area]": "hs sig pct", "masked [% area]": "masked pct"}

TABLE_REGIONS = ("GL", "SO", "NP", "NA", "NS", "MED")
NAMES = {"GL": "Global", "SO": "Southern Ocean", "NP": "North Pacific", "NA": "North Atlantic",
         "NS": "North Sea \\& Norw.\\ Sea", "MED": "Mediterranean", "TR": "Tropics", "AR": "Arctic"}


def fmt(x: float, d: int, signed: bool) -> str:
    s = f"{x:+.{d}f}" if signed else f"{x:.{d}f}"
    s = s.replace("-0." + "0" * d, "0." + "0" * d).replace("+0." + "0" * d, "0." + "0" * d)
    return s.replace("-", "$-$").replace("+", "$+$") if signed else s


def read_rows(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:        # csv module: "NA" stays the string "NA"
        return list(csv.DictReader(fh))


def ssp_period() -> str:
    """Period of the SSP statistics used, e.g. '2071-2098'."""
    try:
        sys.path.insert(0, str(ROOT / "src"))
        from compute_stats import load_stats
        p = {load_stats(s, "hs", "best")["period"] for s in ("ssp126", "ssp585")}
        return p.pop() if len(p) == 1 else "MIXED"
    except Exception:
        return "2071-2100"


def collect(regional_csv: Path, sens_csv: Path) -> dict:
    """All values as {(scenario, region, key): LaTeX string}."""
    if regional_csv.exists():
        rows = read_rows(regional_csv)
    else:
        print(f"note: {regional_csv.name} not found, using {OLD_CSV.name} (original keys only)")
        rows = []
        for r in read_rows(OLD_CSV):
            region = next(k for start, k in OLD_REGION.items() if r["region"].startswith(start))
            rows.append({"scenario": r["scenario"], "region": region,
                         **{new: r[old] for old, new in OLD_COLS.items()}})
    vals = {}
    for r in rows:
        s, g = SCEN[r["scenario"]], r["region"]
        for col, (key, d) in COLS.items():
            if col not in r or r[col] == "":
                continue
            x = float(r[col])
            signed = key in SIGNED
            vals[(s, g, key)] = fmt(x, d, signed)
            if signed:
                vals[(s, g, key + "abs")] = fmt(abs(x), d, False)
        if r.get("wspd dmean pct"):
            vals[(s, g, "resp")] = fmt(float(r["hs dmean pct"]) / float(r["wspd dmean pct"]), 1, False)
    if sens_csv.exists():
        for r in read_rows(sens_csv):
            if r["scenario"] in SCEN:
                for col, key in SENS_COLS.items():
                    vals[(SCEN[r["scenario"]], r["region"], key)] = fmt(float(r[col]), 1, False)
            else:                                    # "expected by chance"
                for col, key in SENS_COLS.items():
                    vals[("chance", "", key)] = fmt(float(r[col]), 1, False)
    return vals


def regional_table(vals: dict) -> list[str]:
    v = lambda s, g, k: vals.get((s, g, k), "--")
    t = ["% Generated by src/make_report_numbers.py -- do not edit by hand.",
         "\\begin{tabular}{l rrr r rrr r r}", "\\toprule",
         " & \\multicolumn{3}{c}{Mean $H_s$} & p90 & \\multicolumn{3}{c}{99th percentile $H_s$}"
         " & $U_{10}$ & $>\\sigma$ \\\\",
         "\\cmidrule(lr){2-4}\\cmidrule(lr){5-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-9}",
         "Region & hist.\\ [m] & $\\Delta$ [m] & $\\Delta$ [\\%] & $\\Delta$ [\\%] & hist.\\ [m] & "
         "$\\Delta$ [m] & $\\Delta$ [\\%] & $\\Delta$ [\\%] & [\\% area] \\\\",
         "\\midrule"]
    for s, label in (("126", "SSP1-2.6"), ("585", "SSP5-8.5")):
        t.append(f"\\multicolumn{{10}}{{l}}{{\\textit{{{label}}}}} \\\\")
        for g in TABLE_REGIONS:
            if (s, g, "dmean") not in vals:
                continue
            t.append(f"\\quad {NAMES[g]} & {v(s, g, 'hmean')} & {v(s, g, 'dmean')} & {v(s, g, 'dmeanpct')} & "
                     f"{v(s, g, 'dpntpct')} & {v(s, g, 'hpnn')} & {v(s, g, 'dpnn')} & {v(s, g, 'dpnnpct')} & "
                     f"{v(s, g, 'wdmeanpct')} & {v(s, g, 'sig')} \\\\")
        t.append("\\addlinespace")
    t[-1] = "\\bottomrule"
    return t + ["\\end{tabular}"]


def sensitivity_table(vals: dict) -> list[str]:
    keys = ("sighalf", "sigone", "sigonehalf", "sigtwo", "sigttest")
    head = "$k=0.5$ & $k=1$ & $k=1.5$ & $k=2$ & t-test"
    t = ["% Generated by src/make_report_numbers.py -- do not edit by hand.",
         "\\begin{tabular}{l rrrrr rrrrr}", "\\toprule",
         " & \\multicolumn{5}{c}{SSP1-2.6} & \\multicolumn{5}{c}{SSP5-8.5} \\\\",
         "\\cmidrule(lr){2-6}\\cmidrule(lr){7-11}",
         f"Region & {head} & {head} \\\\", "\\midrule"]
    for g in TABLE_REGIONS:
        cells = [vals.get((s, g, k), "--") for s in ("126", "585") for k in keys]
        t.append(f"{NAMES[g]} & " + " & ".join(cells) + " \\\\")
    t.append("\\addlinespace")
    chance = [vals.get(("chance", "", k), "--") for k in keys]
    t.append("Expected by chance & " + " & ".join(chance + chance) + " \\\\")
    return t + ["\\bottomrule", "\\end{tabular}"]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--regional", default=REGIONAL, type=Path)
    ap.add_argument("--sensitivity", default=SENSITIVITY, type=Path)
    ap.add_argument("--out", default=ROOT / "report/generated", type=Path)
    ap.add_argument("--period", default=None, help="SSP period; default: read from the statistics")
    a = ap.parse_args()

    vals = collect(a.regional, a.sensitivity)
    period = a.period or ssp_period()
    a.out.mkdir(parents=True, exist_ok=True)
    lines = [f"% Generated by src/make_report_numbers.py from {a.regional.name} -- do not edit by hand.",
             "% Keys are listed in the docstring of src/make_report_numbers.py.",
             f"\\newcommand{{\\SSPperiod}}{{{period.replace('-', '--')}}}",
             f"\\newcommand{{\\SSPyears}}{{{int(period[-4:]) - int(period[:4]) + 1 if period[:4].isdigit() else 30}}}"]
    lines += [f"\\expandafter\\def\\csname r@{s}@{g}@{k}\\endcsname{{{v}}}"
              for (s, g, k), v in sorted(vals.items()) if s != "chance"]
    if ("chance", "", "sighalf") in vals:
        lines.append(f"\\newcommand{{\\ChanceHalf}}{{{vals[('chance', '', 'sighalf')]}}}")
    (a.out / "numbers.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (a.out / "regional_table.tex").write_text("\n".join(regional_table(vals)) + "\n", encoding="utf-8")
    written = ["numbers.tex", "regional_table.tex"]
    if ("585", "GL", "sigttest") in vals:
        (a.out / "sensitivity_table.tex").write_text("\n".join(sensitivity_table(vals)) + "\n", encoding="utf-8")
        written.append("sensitivity_table.tex")
    print(f"wrote {', '.join(written)} in {a.out} (SSP period {period}, {len(vals)} values)")


if __name__ == "__main__":
    main()
