"""Check archived and derived summaries, not underlying mathematical proofs."""
import csv
from pathlib import Path

def need(condition,message):
    if not condition:
        raise ValueError(message)

def read(path):
    with path.open(encoding="utf-8",newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    need(rows and all(None not in r and all(v is not None for v in r.values()) for r in rows),f"malformed {path.name}")
    return rows

def compare(a,b,key,expected,skip):
    ra,rb=read(a),read(b)
    aa={r[key]:r for r in ra}; bb={r[key]:r for r in rb}
    need(len(ra)==len(rb)==len(aa)==len(bb)==expected and aa.keys()==bb.keys(),"row identity mismatch")
    for i in aa:
        x={k:v for k,v in aa[i].items() if k not in skip}
        y={k:v for k,v in bb[i].items() if k not in skip}
        need(x==y,f"row {i} mismatch")
    return expected

def main():
    here=Path(__file__).resolve().parent
    source=here.parent/"source"
    h3=compare(source/"01_h3_full_48_all_minors/beta11_h3_repaired_48_summary.tsv",here/"derived-h3/h3_full_pinned.tsv","idx",48,{"status","factor_support_status"})
    s20=compare(source/"04_dir2_s20_stage_b_w65/s20_sb_w65_batch1_100.tsv",here/"derived-s20/producer_replay_complete.tsv","L",100,{"dt_ms"})
    print(f"PASS H3 {h3}/48 common fields; S20 {s20}/100 non-timing fields")

if __name__=="__main__":
    main()
