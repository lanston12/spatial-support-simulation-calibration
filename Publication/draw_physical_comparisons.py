"""Draw the final three-panel physical comparison from frozen publication tables."""
import argparse
import csv
import io
from pathlib import Path
from zipfile import ZipFile

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent.parent
BLUE, TEAL, ORANGE, SLATE = "#214f79", "#178479", "#b15d22", "#596670"
MATCHED = "Final_Results/Final_Tables/matched_brackets.csv"
CASES = "Final_Results/R5_Lateral_Constraints/R5_lateral_constraint_cases.csv"
BOUNDS = "Final_Results/R5_Lateral_Constraints/R5_lateral_constraint_bounds.csv"

def table(source, name):
    if source.is_dir():
        with (source / name).open(encoding="utf-8-sig", newline="") as stream:
            return list(csv.DictReader(stream))
    with ZipFile(source) as bundle:
        with bundle.open(name) as raw, io.TextIOWrapper(raw, encoding="utf-8-sig", newline="") as stream:
            return list(csv.DictReader(stream))

def panel(ax, title, xlabel):
    ax.set_title(title, weight="semibold", pad=7)
    ax.set_xlabel(xlabel)
    ax.grid(axis="y", alpha=.17)
    ax.set_axisbelow(True)

def render(source, destination):
    matched, bounds, cases = (table(source, name) for name in (MATCHED, BOUNDS, CASES))
    aligned = [row for row in matched if row["scenario"] == "L3_sustained_lead"]
    if {r["plant"] for r in aligned} != {"kinematic", "nonlinear"}:
        raise ValueError("The two matched slow-leader records are required.")
    triples = {(r["lower"], r["upper"], r["independent"]) for r in aligned}
    if len(triples) != 1:
        raise ValueError("The two plants do not share the same endpoints.")
    witness, separation, independent = (100*float(v) for v in triples.pop())
    mpl.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
        "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#67757e", "axes.titlelocation": "left", "svg.fonttype": "none",
        "svg.hashsalt": "finite-support-R5", "pdf.fonttype": 42, "figure.dpi": 115,
        "savefig.facecolor": "white", "lines.linewidth": 1.5,
    })
    fig, (first, path, bicycle) = plt.subplots(1, 3, figsize=(7.14, 2.8), layout="constrained")

    for y, upper, colour in [(1, independent, SLATE), (0, separation, BLUE)]:
        first.plot([witness, upper], [y, y], color=colour, lw=2)
        first.plot(witness, y, "o", color=TEAL, ms=4)
        first.plot(upper, y, "|", color=colour, ms=8, markeredgewidth=1.3)
        first.annotate(f"{upper:.3f}", (upper, y), xytext=(0, 7), textcoords="offset points",
                       fontsize=7.2, ha="center", color=colour)
    first.annotate(f"{witness:.3f}", (witness, 0), xytext=(0, -12), textcoords="offset points",
                   fontsize=7.2, ha="center", color=TEAL)
    first.set_yticks([1, 0], ["Independent", "Separation"])
    first.set_ylim(-.56, 1.56)
    first.set_xlim(65, 96)
    panel(first, "a   Aligned pair", "Body progress (%)")

    names = ["G/high", "S/high", "G/low", "S/low"]
    for i, row in enumerate(bounds):
        lower, upper = (100*float(row[k]) for k in ("path_witness", "matched_path_upper"))
        path.plot([lower, upper], [i, i], color=TEAL, lw=2)
        path.plot(lower, i, "o", color=TEAL, ms=4)
        path.plot(upper, i, "|", color=BLUE, ms=8)
    path.axvline(100*float(bounds[0]["independent_scalar_upper"]), color=SLATE, ls=":")
    path.set_yticks(range(4), names)
    path.invert_yaxis()
    panel(path, "b   Exact-path model", "Path progress (%)")

    case_order = [row["case_id"] for row in bounds]
    for i, row in enumerate(cases):
        offset = (-.20, -.07, .07, .20)[i % 4]
        y = case_order.index(row["case_id"]) + offset
        eligible = row["physical_and_scalar_pass"] == "1"
        bicycle.plot(float(row["max_tire_util"]), y, "o" if eligible else "x",
                     color=TEAL if eligible else ORANGE, ms=4.3)
    bicycle.axvline(1.0001, color=SLATE, ls=":")
    bicycle.set_yticks(range(4), names)
    bicycle.invert_yaxis()
    panel(bicycle, "c   Free-tracking tests", "Peak axle-force utilisation")
    bicycle.legend(handles=[
        Line2D([], [], ls="", marker="o", color=TEAL, label="Eligible"),
        Line2D([], [], ls="", marker="x", color=ORANGE, label="Failed"),
    ], loc="best", fontsize=6)

    destination.mkdir(parents=True, exist_ok=True)
    for ext, meta in [("pdf", {"CreationDate": None, "ModDate": None}), ("svg", {"Date": None}),
                      ("png", {"Software": "Matplotlib"})]:
        fig.savefig(destination / ("fig11_physical_comparisons." + ext), bbox_inches="tight", pad_inches=.08, dpi=600, metadata=meta)
    plt.close(fig)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    default_source = ROOT if (ROOT / MATCHED).is_file() else ROOT / "Reproduction" / "SMPT_R5_REPRODUCIBILITY.zip"
    parser.add_argument("--input", type=Path, default=default_source)
    parser.add_argument("--output", type=Path, default=ROOT / "figures")
    options = parser.parse_args()
    render(options.input, options.output)
