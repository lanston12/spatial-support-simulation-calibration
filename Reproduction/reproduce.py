"""Regenerate the two new analyses, publication tables/figures and verification summary."""
import argparse,subprocess,sys
from pathlib import Path
here=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--verify-only',action='store_true');p.add_argument('--latex',action='store_true');args=p.parse_args()
steps=[] if args.verify_only else ['Python/information_value.py','Python/lateral_constraints.py','Python/analytic_checks.py','Python/build_tables.py','Python/build_figures.py']
for step in ['tests/verify_frozen.py']+steps+['tests/verify.py']:
    print('Executing '+step,flush=True)
    subprocess.run([sys.executable,str(here/step)],check=True,cwd=here.parent)
if args.latex:
    for folder,name in [('Main_Manuscript','Main_Manuscript'),('Supplementary_Material','Supplementary_Material')]:
        subprocess.run(['latexmk','-pdf','-interaction=nonstopmode','-halt-on-error',name+'.tex'],check=True,cwd=here.parent/folder)
