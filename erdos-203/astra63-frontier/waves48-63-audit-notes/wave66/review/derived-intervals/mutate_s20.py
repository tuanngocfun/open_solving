import csv, sys
from pathlib import Path
if len(sys.argv)!=3: raise SystemExit('usage: mutate_s20.py SOURCE_TSV OUTPUT_TSV')
src,dst=map(Path,sys.argv[1:])
with src.open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
if len(rows)!=100:raise ValueError('expected 100 rows')
# Mutate first row, which original verifier spot checks; 1 is always a divisor but not the true gcd.
rows[0].update(bits='1',G_hex='1',qS='0',qR='0',qTot='0',nz='0',tcap='0')
with dst.open('w') as f:
    w=csv.DictWriter(f,delimiter='\t',fieldnames=rows[0],lineterminator='\n')
    w.writeheader();w.writerows(rows)
