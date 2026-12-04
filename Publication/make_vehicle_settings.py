"""Generate the supplemental R4 configuration table from the frozen plan.

Run from the extracted reproduction package. The R4 bridge and the exact
nested R2 engine are checked against the supplied frozen manifests. This
script reads configuration files only.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent.parent
PLAN = "Final_Results/Frozen_R4_2/bridge_plans.json"
BRIDGE = "Reproduction/Python/frozen/SMPT_R4_bridge.py"
MATLAB = "Reproduction/MATLAB/SMPT_R4_Validation.m"
ARCHIVE = "Reproduction/inputs/R4_BRIDGE_INPUT.zip"
SETTINGS = {
    "L1_straight": "Straight", "L2_curve": "Curve", "L3_two": "Two vehicles",
    "L4_async_A": "Async. A", "L4_async_B": "Async. B", "L3_sustained_lead": "Slow leader",
}
ROADS = {"straight": "Straight", "recovery": "Recovery curve", "lane_change": "Lane change"}
LEADERS = {"none": "None", "brake_pulse": "Brake pulse", "cruise": "Cruise",
           "sustained_slow": "Sustained slow"}


def read_sources(root):
    digests = json.loads((root / "Reproduction/configs/frozen_sha256.json").read_bytes())
    for name in (PLAN, BRIDGE, MATLAB, ARCHIVE):
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != digests[name]:
            raise ValueError("Frozen input differs from its recorded SHA-256: " + name)
    with ZipFile(root / ARCHIVE) as outer:
        data = outer.read("SMPT_RECONSTRUCTION/reproduction/R2_REPRO_LIGHT.zip")
        with ZipFile(io.BytesIO(data)) as inner:
            engine = inner.read("repro/engine.py")
    report = json.loads((root / "Final_Results/Frozen_R4_2/BRIDGE_REPORT.json").read_bytes())
    if hashlib.sha256(engine).hexdigest() != report["source_hashes"]["engine.py"]:
        raise ValueError("The nested engine differs from the one loaded by the R4 bridge.")
    return json.loads((root / PLAN).read_bytes())


def generate(root, output):
    plan = read_sources(root)
    rows, tex = [], [r"\begin{tabular}{@{}lllcll@{}}\toprule",
        r"Setting & Road & Prescribed leader & $N$ & $(t_{0,i},D_i,H_i)$ (s, s, m) & $g_0$ (m) \\\midrule"]
    for case in plan["scenarios"]:
        specs = case["vehicles"]
        specs = specs if isinstance(specs, list) else [specs]
        has_leader = case["leader"] != "none"
        count = len(specs) + int(has_leader)
        setting, road, leader = SETTINGS[case["name"]], ROADS[case["road"]], LEADERS[case["leader"]]
        triples = []
        for index, v in enumerate(specs, start=int(has_leader)):
            triples.append(f"({v['t0']:g}, {v['D']:g}, {v['H']:g})")
            rows.append({"case_id": case["name"], "road": case["road"], "total_vehicles": count,
                         "leader_profile": case["leader"], "bridge_vehicle_index": index,
                         "onset_s": v["t0"], "duration_s": v["D"], "support_m": v["H"],
                         "adhesion": plan["mu"], "initial_longitudinal_spacing_m": plan["gap"] if count>1 else "",
                         "control_s": plan["step"], "nominal_substep_s": plan["substep"]})
        blocks = [", ".join(triples[j:j+2]) for j in range(0,len(triples),2)]
        cells = (r"\shortstack[l]{" + r"\\ ".join(blocks) + "}") if len(blocks)>1 else blocks[0]
        gap = f"{plan['gap']:g}" if count>1 else "---"
        tex.append(" & ".join((setting,road,leader,str(count),cells,gap)) + r" \\")
    tex.extend([r"\midrule",
        r"\multicolumn{6}{@{}l}{All settings: $\mu="+f"{plan['mu']:g}"+r"$, control period $"+f"{plan['step']:.2f}"+r"$ s, nominal integration step $"+f"{plan['substep']:.2f}"+r"$ s.} \\",
        r"\bottomrule\end{tabular}"])
    output.mkdir(parents=True,exist_ok=True)
    (output / "vehicle_settings.tex").write_text("\n".join(tex)+"\n",encoding="utf8")
    (output / "Publication").mkdir(exist_ok=True)
    with (output / "Publication" / "vehicle_settings.csv").open("w",newline="",encoding="utf8") as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,default=ROOT)
    p.add_argument("--output",type=Path,default=ROOT)
    a=p.parse_args()
    generate(a.data_root,a.output)
