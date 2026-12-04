# Reproducing the finite-support calibration

Extract the reproducibility ZIP into a writable folder. Start in the folder containing both `Reproduction` and `Final_Results`. All paths used by the programs resolve from the source files. The calculations can run offline once the numerical dependencies are installed.

## Standard run

The verified environment used 64-bit Windows, CPython 3.9.1, NumPy 2.0.0, SciPy 1.13.1 and Matplotlib 3.9.4. On Windows with Python 3.9 installed, the following commands create an isolated environment and regenerate the numerical work.

```powershell
py -3.9 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r Reproduction/requirements.txt
.\.venv\Scripts\python.exe Reproduction/reproduce.py
```

In an existing environment with these packages, use `python Reproduction/reproduce.py`. The entry point verifies archived input hashes, solves the support sweep, runs the four factor combinations, checks the analytic compatibility threshold and path bounds, rebuilds every table and figure, then verifies the rational certificates and eligibility decisions. Re-running replaces generated R5 tables and images. Frozen source directories are read-only inputs to this workflow. A numerical search can return a different status on another platform. The reported bounds are defined by the feasible witnesses and upper certificates.

## Quick numerical check

```text
python Reproduction/reproduce.py --verify-only
```

The package includes decimal results and exact rational certificate strings. Verification reconstructs the four-duration endpoint constraints, objectives and dual box corrections without calling the search optimizer. It checks all 834 support–prior pairs, archived suite counts, path-bound certificates, axle utilization and the availability of each vehicle witness. The summary is written to `Final_Results/Final_Tables/verification_summary.json`.

## Independent MATLAB generators

The standard Python run uses the frozen R3 and R4.2 numerical records as inputs. To recompute those inputs, use MATLAB R2022b and a separate output location. The wrapper stages the unchanged MATLAB and Python source, bridge package and manifest together as required by the original entry points. Example from PowerShell, using the virtual environment above:

```powershell
.\.venv\Scripts\python.exe Reproduction/scripts/replay_frozen.py --generation both --matlab 'D:\MATLAB\R2022b\bin\matlab.exe' --out "$env:TEMP\SMPT_MATLAB_REPLAY"
```

The R3 invocation reproduces the mathematical run without historical archive analysis, matching the original recorded scope. R4.2 runs the MATLAB core from scratch and launches its Python continuous optimizer and vehicle bridge with the explicit path of the active interpreter. It uses the 3-member lossless R2 input subset and verifies its member hashes. The terminal R4 report records 37 checks and both module outcomes. Elapsed time depends on the machine and MATLAB startup.

## Publication files

`python Reproduction/reproduce.py --latex` regenerates results and compiles both documents using a LaTeX installation with `latexmk`, pdfLaTeX, BibTeX, `elsarticle`, its numerical bibliography style and the packages named in the two document preambles. The dedicated flat LaTeX package also builds directly with `latexmk -pdf Main_Manuscript.tex` and `latexmk -pdf Supplementary_Material.tex` in its extraction directory. Editable SVGs and 600 dpi PNGs are generated alongside the publication PDFs by `Python/build_figures.py`.

## Output interpretation

- `Frozen_R3` contains exact-endpoint, inverse and factorial design results. `Frozen_R4_2` supplies nine anchor optimizations, a grid comparison, vehicle hierarchy and compatibility diagnostics.
- `R5_Information_Value` contains the entire adaptive sample, status and raw numerical bounds, exact replayable certificates, sampled peaks, boundary tests and the high-support analytical check.
- `R5_Lateral_Constraints` contains the four cases. The bicycle and exact-path domains use different metrics and different bounds. A blank bicycle witness means that neither tested schedule passed every criterion.
- `Final_Tables` and `Figure_Data` provide display inputs. The figure-source map identifies the parent tables. A flow diagram uses the manuscript equations and the plotting source.
- The input archive and its original component names retain their provenance. The source project supplies the complete earlier submission archive. Public redistribution and licensing are author decisions.
