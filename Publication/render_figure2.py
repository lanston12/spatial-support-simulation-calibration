"""Render the endpoint figure from the four archived R5 CSVs (no simulation)."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

edition = Path(__file__).resolve().parent.parent
data_files = {
    "fig02_endpoint_slice": "Final_Results/Figure_Data/fig02_endpoint_slice.csv",
    "nominal_reference": "Final_Results/Frozen_R3/nominal_reference.csv",
    "nominal_optimal_witness": "Final_Results/Frozen_R3/nominal_optimal_witness.csv",
    "reserve_margin": "Final_Results/Frozen_R4_2/reserve_margin.csv"
}

def read_table(name):
    with (edition / data_files[name]).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

def column(rows, name):
    return np.array([float(row[name]) for row in rows])

def axes_labels(ax, title, x, y):
    ax.set_title(title, loc="left", fontweight="semibold", pad=7)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.grid(axis="y", alpha=.17)
    ax.set_axisbelow(True)

slices = read_table("fig02_endpoint_slice")
nominal = read_table("nominal_reference")[0]
witness = read_table("nominal_optimal_witness")
margin = [row for row in read_table("reserve_margin") if row["viable"] == "1"]
(edition / "figures").mkdir(exist_ok=True)

mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.5, "axes.titlesize": 10.5,
    "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "legend.fontsize": 8.3, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#67757e", "svg.fonttype": "none", "svg.hashsalt": "finite-support-R5.1",
    "pdf.fonttype": 42, "savefig.facecolor": "white", "lines.linewidth": 1.5,
})
blue, teal, orange, grey = "#214f79", "#178479", "#b15d22", "#596670"
fig, axes = plt.subplots(2, 2, figsize=(7.05, 5.0), layout="constrained")
speed = column(slices, "w_mps")
low, high, reserve = (column(slices, name) for name in ["L_m", "U_m", "reserve_cap_m"])
valid = np.array([bool(row["J_if_admissible"]) for row in slices])
assert np.array_equal(valid, low <= np.minimum(high, reserve))

ax = axes[0, 0]
ax.fill_between(speed, low, np.minimum(high, reserve), where=valid, color="#a5c8c2")
ax.plot(speed, low, color=blue, label="Minimum")
ax.plot(speed, high, color=grey, ls="--", label="Maximum")
ax.plot(speed, reserve, color=orange, label="Reserve cap")
ax.scatter(float(nominal["terminal_speed_mps"]), float(nominal["distance_at_release_m"]), s=22, color="black", zorder=3)
axes_labels(ax, "(a)  Release endpoints", "Release speed (m/s)", "Outage distance (m)")
ax.legend(ncol=2, columnspacing=.8, handlelength=1.7, loc="lower left")

ax = axes[0, 1]
progress = column([row for row in slices if row["J_if_admissible"]], "J_if_admissible")
ax.plot(speed[valid], 100 * progress, color=blue)
ax.scatter(float(nominal["terminal_speed_mps"]), 100 * float(nominal["P_upper"]), s=27, color=orange)
axes_labels(ax, "(b)  Full-window objective", "Release speed (m/s)", "Maximum progress (%)")

ax = axes[1, 0]
duration = float(nominal["outage_s"])
delay = float(nominal["delay_s"])
v0 = float(nominal["V_mps"])
brake = float(nominal["brake_mps2"])
witness = [row for row in witness if float(row["time_since_outage_s"]) <= duration + 1e-6]
ax.plot(column(witness, "time_since_outage_s"), column(witness, "speed_mps"), color=blue, label="Optimal witness")
ax.plot([0, delay, duration], [v0, v0, max(0, v0-brake*(duration-delay))], color=grey, ls="--", label="Immediate braking")
axes_labels(ax, "(c)  Feasible speed histories", "Time since outage (s)", "Speed (m/s)")
ax.legend(loc="upper right")

ax = axes[1, 1]
ax.plot(column(margin, "extra_margin_m"), 100*column(margin, "P_offline"), "-o", color=blue, ms=3, label="Known release")
ax.plot(column(margin, "extra_margin_m"), 100*column(margin, "P_late"), "--s", color=teal, ms=3, label="Late braking")
axes_labels(ax, "(d)  Additional reserve", "Extra reserve (m)", "Task progress (%)")
ax.legend(loc="upper right")

for ext, metadata in [("pdf", {"CreationDate": None, "ModDate": None}), ("svg", {"Date": None}), ("png", {"Software": "Matplotlib"})]:
    fig.savefig(edition / "figures" / ("fig02." + ext), dpi=600, bbox_inches="tight", pad_inches=.08, metadata=metadata)
plt.close(fig)
