# Simulation calibration under finite spatial information support

Numerical inputs, original programs, certificates and vehicle trajectories for **Reachability-based simulation calibration and service-loss decomposition under spatial information degradation**, by Jianbo Feng, Bingying Guo and Zepeng Gao.

## Verify the reported results

Extract the release into a writable directory. In the directory containing Reproduction and Final_Results, use Python 3.9 and the package versions listed in the included requirements file.

~~~text
python -m pip install -r Reproduction/requirements.txt
python Reproduction/reproduce.py --verify-only
~~~

Verification replays the rational endpoint certificates and checks the recorded traces. The summary in Final_Results/Final_Tables/verification_summary.json covers 834 support–prior cases at 278 supports, 37 frozen checks, 48 matched vehicle simulations and 16 curvature/adhesion runs. Five of the latter pass the sampled criteria and eleven fail. Both outcomes are present.

## Illustrated edition

Version 1.1.0 adds the editable figure sources, the six-setting table generator and one previously archived example-trajectory CSV. All scientific files supplied in version 1.0.0 retain their original bytes. The original release is available at [v1.0.0](https://github.com/lanston12/spatial-support-simulation-calibration/releases/tag/v1.0.0).

To redraw the eleven main figures and the supplemental figure and regenerate the six-setting table from frozen files, run the following command from the root.

~~~text
python Publication/render_illustrated.py --output illustrated-build
~~~

See [the production instructions](Publication/README.md) for formats and dependencies and [the figure map](Publication/FIGURE_MAP.csv) for the inputs to each illustration. Original scientific reproduction commands and MATLAB dependencies are documented in [the archived instructions](Reproduction/README_REPRODUCE.md). Running the original entry point without the verification flag executes the underlying numerical calculations. The SHA256SUMS.txt manifest lists the released files.
