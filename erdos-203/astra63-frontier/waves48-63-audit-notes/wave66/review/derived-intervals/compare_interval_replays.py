import csv, sys
from pathlib import Path
def read(path):
    with path.open() as fh:
        return list(csv.DictReader(fh,delimiter='\t'))
def compare(a,b,key,name):
    if len(a)!=len(b) or len(a)!=len({r['L'] for r in a}):
        raise ValueError('identity mismatch')
    for x,y in zip(a,b):
        if {k:v for k,v in x.items() if k!=key}!={k:v for k,v in y.items() if k!=key}:
            raise ValueError(f'{name} mismatch at {x["L"]}')
    print(name,len(a),'all non-timing fields equal; timing differs',sum(x[key]!=y[key] for x,y in zip(a,b)))
if len(sys.argv)!=4:raise SystemExit('usage: compare_interval_replays.py W66_UNPACK S18_REPLAY S20_REPLAY')
w66,p18,p20=map(Path,sys.argv[1:])
s18=w66/'02_issue3_replay_and_s18';s20=w66/'04_dir2_s20_100_200'
compare(read(p18),read(s18/'s18_regen_in95_10.tsv')+read(s18/'s18_regen_w63delta_10.tsv'),'dt_s','S18')
compare(read(p20),read(s20/'s20_sb_w66_batch2_100_200.tsv'),'dt_ms','S20')
