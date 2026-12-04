"""Run the unchanged MATLAB generators in a separate specified directory."""
import argparse,shutil,subprocess,sys,zipfile
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--matlab',default='matlab');p.add_argument('--out',type=Path,required=True);p.add_argument('--generation',choices=['3','4','both'],default='both');args=p.parse_args()
root=Path(__file__).resolve().parents[1];work=args.out.resolve();stage=work/'source'
if root==work or root in work.parents:raise SystemExit('Choose an output directory outside the reproduction source tree.')
stage.mkdir(parents=True,exist_ok=True)
for pattern in ['MATLAB/*.m','inputs/*','Python/frozen/*.py']:
    for src in root.glob(pattern):shutil.copy2(src,stage/src.name)
def esc(p):return str(p).replace("'","''")
pre="cd('%s');set(groot,'defaultFigureVisible','off');"%esc(stage)
if args.generation in ('3','both'):
    cmd="SMPT_R3_Validation('','%s')"%esc(work/'R3')
    subprocess.run([args.matlab,'-batch',pre+cmd],cwd=stage,check=True)
if args.generation in ('4','both'):
    cmd="SMPT_R4_Validation('%s','%s','%s')"%(esc(stage/'R4_BRIDGE_INPUT.zip'),esc(work/'R4'),esc(sys.executable))
    subprocess.run([args.matlab,'-batch',pre+cmd],cwd=stage,check=True)
