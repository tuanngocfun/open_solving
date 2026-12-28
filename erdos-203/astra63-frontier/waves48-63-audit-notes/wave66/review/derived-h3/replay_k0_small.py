"""Try corrected normalized recurrence on all surviving census candidates q<=19.
Other three (q=71,73,2111) remain outside this run. CAP is not an exclusion."""
import csv
from pathlib import Path
from replay_ten_corrected import run
def main():
    p=Path(__file__).with_name("h3_census_geometry.tsv")
    with p.open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    for r in rows:
        if r["K0_mod_q"]!="0" or r["geometry_filter"]!="NOT_FILTERED":
            continue
        idx,q,m=(int(r[x]) for x in ("row","q","m"))
        if q>19:
            continue
        t=tuple(int(r[x]) for x in ("a","b","c","d"))
        status,w,hist,split,covers,example=run(t,q,m)
        print(idx,t,q,m,status,w,"states",hist,"split",split,
              "covers",covers,"example",example,flush=True)
if __name__=="__main__":
    main()
