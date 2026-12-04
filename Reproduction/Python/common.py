"""Paths and CSV utilities for the stand-alone R5 reconstruction."""
import csv
import json
import os
from pathlib import Path
import sys

for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
ROOT=Path(__file__).resolve().parents[2]
FROZEN=ROOT/'Final_Results'/'Frozen_R4_2'
R3=ROOT/'Final_Results'/'Frozen_R3'
INFO=ROOT/'Final_Results'/'R5_Information_Value'
LAT=ROOT/'Final_Results'/'R5_Lateral_Constraints'
FIGDATA=ROOT/'Final_Results'/'Figure_Data'
TABLE=ROOT/'Final_Results'/'Final_Tables'
FROZEN_CODE=Path(__file__).resolve().parent/'frozen'
sys.path.insert(0,str(FROZEN_CODE))
def read_csv(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def write_csv(path,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
def read_json(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))
