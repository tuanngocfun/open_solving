#!/usr/bin/env python3
"""Independent public S18 partition reconciliation. Reads selected public members only."""
from pathlib import Path
from fractions import Fraction as F
import argparse,zipfile,csv,io,hashlib

def require(ok, message):
    if not ok: raise ValueError(message)

def rows(b): return list(csv.DictReader(io.StringIO(b.decode()), delimiter="\t"))
def member(z, suffix):
    m=[n for n in z.namelist() if n.endswith(suffix)]
    require(len(m)==1, ("unique member not found", suffix))
    return z.read(m[0])
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("w64","w66","w68","w69","w70"):
        p.add_argument("--"+k, required=True, type=Path, help="original wave ZIP")
    p.add_argument("--producer", required=True, type=Path)
    a=p.parse_args()
    with zipfile.ZipFile(a.w64) as z:
        btarget=z.read("wave_64/w64_s3/replay_inputs/s18_in95_100.txt")
        bref=z.read("wave_63/w63_s5_S18/s18_in95_100_sb_w63.tsv")
        bs17=z.read("wave_64/w64_s4/s17_in95_100_sb_w64.tsv")
        bcensus=z.read("wave_64/w64_s3/replay_inputs/s18_cnt_e.txt")
    pins=[("target",btarget,"5b0aa81ce0b1e36f4a964a427f271656425f379149255a60b815bb0d587ea2bb"),
          ("S18 reference",bref,"3413714d49bfa8d55967c305f835a6d6f9437b00c7b9c796b1f06acf2b1da610"),
          ("S17 reference",bs17,"f0fcd20667cf9ce3860e7fa59dbbe25c1781e94f5d0f56f3dd5c0150a0b0bdfc"),
          ("Census",bcensus,"e3c4728f680416e5a9ec5d8d2f86466c1454c7d14204075ea24778c4e789e893"),
          ("Producer",a.producer.read_bytes(),"e4bb272577eb40f7f3f8e8c7c3776b8e4ea5a3dfb37bfa6cdee02ca2b6840ce1")]
    for label,data,digest in pins: require(hashlib.sha256(data).hexdigest()==digest,label+" pin mismatch")
    print("5/5 upstream SHA-256 pins PASS")
    target=[int(x) for x in btarget.split()]
    ref=rows(bref)
    require(len(ref)==len(target)==len(set(target))==187,"incorrect reference size")
    require([int(r["L"]) for r in ref]==target,"incorrect reference order")
    fields=("L","bits","nz","tcap","qS","qR","qTot","closed","G_hex")
    parts=[]
    for wave,lo,hi,suffix in [(66,0,10,"s18_regen_in95_10.tsv"),(68,10,20,"s18_regen_in95_10_20_w68.tsv"),(69,20,60,"s18_regen_in95_20_60_w69.tsv"),(70,60,187,"s18_regen_in95_60_187_w70.tsv")]:
        with zipfile.ZipFile(getattr(a,f"w{wave}")) as z:
            rr=rows(member(z,suffix))
        require([int(r["L"]) for r in rr]==target[lo:hi],f"W{wave} slice mismatch")
        require(all(all(r[k]==q[k] for k in fields) for r,q in zip(rr,ref[lo:hi])),f"W{wave} field mismatch")
        parts.extend(rr)
        print(f"Wave{wave} [{lo},{hi}): {len(rr)} rows; {len(rr)*9} fields")
    require([int(r["L"]) for r in parts]==target,"partition mismatch")
    for r in parts:
        require(F(r["qS"])+F(r["qR"])==F(r["qTot"])<1 and r["closed"]=="1","incorrect charge")
        require(int(r["bits"])==int(r["G_hex"],16).bit_length() and 0<=int(r["nz"])<=int(r["tcap"]),"incorrect G metadata")
    batch=parts[60:187]
    mx=max((F(r["qTot"]),int(r["L"])) for r in batch)
    print("187/187 public rows, 1683/1683 non-timing fields, no duplicate/gap; all charges <1")
    print("Wave70 maximum",str(mx[0]),"L",mx[1])
    # Actual W70 sample selection excludes final row for default sample=8.
    ls=[int(r["L"]) for r in batch]
    sample=sorted(set([ls[0],ls[-1],mx[1]]+ls[::max(1,len(ls)//8)]))[:8]
    print("W70 default sample last included?",ls[-1] in sample,"max included?",mx[1] in sample)
if __name__=="__main__":main()
