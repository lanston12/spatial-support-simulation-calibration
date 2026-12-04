# Illustrated manuscript production files

The numerical inputs and the original MATLAB and Python research programs are in the accompanying numerical reproducibility release. For the illustrated edition use the v1.1.0 package. It adds the plotting sources, frozen example curves and settings-table generator. The v1.0.0 scientific release remains available.

Use CPython 3.9 with the released requirements. The reference environment uses NumPy 2.0.0, SciPy 1.13.1 and Matplotlib 3.9.4. From an extracted package containing Final_Results, Publication and Reproduction, run

~~~text
python -m pip install -r Reproduction/requirements.txt
python Reproduction/reproduce.py --verify-only
python Publication/render_illustrated.py --output illustrated-build
~~~

The output contains eleven main figures and one supplemental figure as vector PDF, text-based SVG and 600 dpi PNG. It also contains the LaTeX table body vehicle_settings.tex and the machine-readable Publication/vehicle_settings.csv. FIGURE_MAP.csv maps printed figure numbers and manuscript labels to renderers and frozen input files. The three new explanatory figures are drawn by draw_schematics.py. Shapes in those figures illustrate definitions and observation histories.

For manuscript production, use the separate LaTeX source package. It includes the precomputed table body and figure PDFs. TeX Live with pdfLaTeX, BibTeX, kpsewhich and the elsarticle class is sufficient. Use Python 3.9 or newer to run build_manuscripts.py. Its optional --build-dir flag retains the final AUX and logs. A native LaTeX workflow can build the two supplied TeX files directly with latexmk. After citing a new reference, use the build script to regenerate the BBL and companion map before packaging the updated source.
