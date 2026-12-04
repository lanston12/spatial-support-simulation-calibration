"""Rebuild the illustrated figures and supplemental settings table from frozen files."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent


def render_retained(data, output):
    # The archived routines write working plot tables. Run them in a disposable
    # copy so the caller's frozen directory is always read-only.
    with tempfile.TemporaryDirectory(prefix="smpt-retained-plots-") as temporary:
        scratch=Path(temporary)
        shutil.copytree(data/"Reproduction"/"Python",scratch/"Reproduction"/"Python",
                        ignore=shutil.ignore_patterns("__pycache__","*.pyc"))
        shutil.copytree(data/"Final_Results",scratch/"Final_Results")
        (scratch/"Publication").mkdir()
        renderer=data/"Publication"/"render_figure2.py"
        if not renderer.is_file():
            renderer=HERE/"render_figure2.py"
        shutil.copy2(renderer,scratch/"Publication"/renderer.name)
        subprocess.run([sys.executable,str(scratch/"Publication"/renderer.name)],check=True)
        subprocess.run([sys.executable,"-c",
                        "import build_figures as f\nf.causal()\n"
                        "original_panel=f.panel\n"
                        "def panel(ax,title,x='',y=''):\n"
                        "    original_panel(ax,title.replace('Fresh-seed runs','Independent random seeds'),x,y)\n"
                        "f.panel=panel\nf.supplemental()"],
                       cwd=scratch/"Reproduction"/"Python",check=True)
        retained=[(scratch/"figures","fig02",output/"figures","fig03_release_endpoints"),
                  (scratch/"Main_Manuscript"/"figures","fig05",output/"figures","fig08_causal_reference"),
                  (scratch/"Supplementary_Material"/"supplementary_figures","figS01",output/"supplementary_figures","figS01")]
        for source,old,destination,new in retained:
            destination.mkdir(parents=True,exist_ok=True)
            for ext in (".pdf",".svg",".png"):
                shutil.copyfile(source/(old+ext),destination/(new+ext))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,default=ROOT,help="extracted reproducibility package")
    p.add_argument("--output",type=Path,default=ROOT,help="destination for figures and settings")
    args=p.parse_args();data=args.data_root.resolve();out=args.output.resolve()
    for script,argv in [
        ("draw_schematics.py",["--output",out/"figures"]),
        ("draw_numeric_figures.py",["--data-root",data,"--output",out/"figures"]),
        ("draw_physical_comparisons.py",["--input",data,"--output",out/"figures"]),
        ("make_vehicle_settings.py",["--data-root",data,"--output",out])]:
        subprocess.run([sys.executable,str(HERE/script),*map(str,argv)],check=True)
    render_retained(data,out)


if __name__=="__main__":
    main()
