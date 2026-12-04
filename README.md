# Simulation calibration under finite spatial information support

Numerical inputs, original programs, certificates and vehicle trajectories for **Reachability-based simulation calibration and service-loss decomposition under spatial information degradation**, by Jianbo Feng, Bingying Guo and Zepeng Gao.

## Verify the reported results

Extract the release into a writable directory. In the directory containing Reproduction and Final_Results, use Python 3.9 and the package versions listed in the included requirements file.

~~~text
python -m pip install -r Reproduction/requirements.txt
python Reproduction/reproduce.py --verify-only
~~~

Verification replays the rational endpoint certificates and checks the recorded traces. The summary in Final_Results/Final_Tables/verification_summary.json covers 834 support–prior cases at 278 supports, 37 frozen checks, 48 matched vehicle simulations and 16 curvature/adhesion runs. Five of the latter pass the sampled criteria and eleven fail. Both outcomes are present.

## Reproduce the numerical calculations and figures

The original entry point and its frozen input manifest are included byte for byte. Running it without arguments regenerates the numerical results from the supplied inputs. For the final presentation of Figures 2 and 8, the additional scripts read the archived CSVs directly.

~~~text
python Reproduction/reproduce.py
python Publication/render_figure2.py
python Publication/render_figure8.py
~~~

To produce just the numerical display tables from archived data, run `python Reproduction/Python/build_tables.py`. The table-building step also creates the table used in final Figure 8(a). It is included in the release so the figure can be drawn immediately. Figure output is written to the figures directory.

The earlier MATLAB and Python bridge programs and their tracked input archive are required by the original frozen-input verifier. Reproduction/README_REPRODUCE.md documents those commands. The published package focuses on numerical reproduction. Manuscript source and journal correspondence are distributed separately; the original script's optional LaTeX mode belongs to the full author archive.

SHA256SUMS.txt lists the released source and data file hashes. The manuscript cites release v1.0.0.
