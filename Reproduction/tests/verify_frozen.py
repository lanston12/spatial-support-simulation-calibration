"""Verify the exact archived inputs from an extracted project tree."""
from pathlib import Path
import hashlib,json
ROOT=Path(__file__).resolve().parents[2]
def verify():
    spec=json.loads((ROOT/'Reproduction/configs/frozen_sha256.json').read_text(encoding='utf8'))
    for name,expected in spec.items():
        p=ROOT/name
        digest=hashlib.sha256()
        with p.open('rb') as f:
            for chunk in iter(lambda:f.read(1<<20),b''):digest.update(chunk)
        if digest.hexdigest()!=expected:raise RuntimeError('Archived input differs: '+name)
    print('Verified SHA-256 for %d archived files'%len(spec),flush=True)
if __name__=='__main__':verify()
