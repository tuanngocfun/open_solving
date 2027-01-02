#!/usr/bin/env python3
"""Mathematical verifier regression examples only; temporary local tables."""
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

def need(condition, message):
    if not condition:
        raise RuntimeError(message)

def main(source, w66):
    sys.path.insert(0, str(source.resolve()))
    import replay_semantic_w67 as eng
    ctx=eng.GmpContext()
    g=ctx.full_gcd_int(48)
    need(g==5*7*13*17*97, "actual full gcd")
    true_order={p:eng.joint_order(p,48) for p in (5,7,13,17,97)}
    true_density=sum((Fraction(1,e) for e in true_order.values()),Fraction())
    need(true_density==Fraction(7,12), "true density")
    comp=1105
    need(comp==5*13*17 and eng.joint_order(comp,48)==48, "composite mislabeled")
    claimed=sum((Fraction(1,eng.joint_order(p,48)) for p in (7,comp,97)),Fraction())
    need(claimed==Fraction(5,24), "bad residual sum")
    # Put 1/2 in inherited known bound: the claimed closure 17/24 is less than 1,
    # while the genuinely expanded sum would be 13/12. This is a synthetic
    # table proving a verifier gap, not a covering system or genuine D1 claim.
    with tempfile.TemporaryDirectory() as td:
        t=Path(td)/"composite.tsv"
        t.write_text(eng.D1_14_HEADER+"\n"+"\t".join(map(str,[48,500000000000,0,"1/2","FREE_GT_1",0,g.bit_length(),g,"7*97*1105",3,"5/24","17/24","7/24","CLOSED_GT1_FACTORED"]))+"\n")
        need(eng.main(["--track",f"composite:d1_14:{t}","--d1-p-cutoff","3","--per-track","1"])==0,"expected current gap")
        print(f"COMPOSITE_FACTOR_ACCEPTED: L=48 actual gcd={g}, orders={true_order}, exact density={true_density}, claimed={claimed}")
        # A valid prior real D1 row has a pinned nonzero known density. Replace
        # that value by zero without changing the actual GCD or prime factors.
        p=w66/"derived-finite/d1_corrected_arithmetic.tsv"
        lines=p.read_text().splitlines()
        c=lines[1].split("\t")
        exact_free=c[15]
        actual_known=c[3]
        c=c[:14]
        c[1]="0";c[2]="0";c[3]="0";c[10]=exact_free;c[11]=exact_free;c[12]=str(1-Fraction(exact_free))
        t.write_text(eng.D1_14_HEADER+"\n"+"\t".join(c)+"\n")
        need(eng.main(["--track",f"unpinned:d1_14:{t}","--per-track","1"])==0,"expected current gap")
        print(f"UNPINNED_KNOWN_ACCEPTED: L={c[0]} expected pinned known={actual_known}, claimed=0")
        t.write_text(eng.D1_7_HEADER+"\n4\t0\t0\tFREE_EQ_1\t0\t3\t5\n")
        need(eng.main(["--track",f"status:d1_7:{t}","--d1-p-cutoff","3","--per-track","1"])==0,"expected current gap")
        print("D1_7_CONTRADICTORY_STATUS_ACCEPTED: Gfree=5 but status=FREE_EQ_1")
        # Demonstrate sample vs complete structural validation distinction.
        t.write_text(eng.D1_7_HEADER+"\n1\t0\t0\tFREE_EQ_1\t0\t1\t1\n2\tmalformed\n")
        need(eng.main(["--track",f"sample:d1_7:{t}","--d1-p-cutoff","3","--per-track","1"])==0,"expected current sample gap")
        print("UNSAMPLED_MALFORMED_ROW_ACCEPTED: structural guard checks only L in unselected rows")
        # duplicate across tracks is permitted; not wrong for disjoint scenarios,
        # but cannot support a unique closed-L ledger count.
        t.write_text(eng.D1_7_HEADER+"\n1\t0\t0\tFREE_EQ_1\t0\t1\t1\n")
        need(eng.main(["--track",f"first:d1_7:{t}","--track",f"second:d1_7:{t}","--d1-p-cutoff","3","--per-track","1"])==0,"expected repeated track")
        print("REPEATED_TRACK_COUNT_ACCEPTED: two row evaluations but one distinct L")
if __name__=="__main__":
    if len(sys.argv)!=3: raise SystemExit("usage: check_semantic_scope.py W67_SEMANTIC_DIRECTORY W66_INPUT_DIRECTORY")
    main(Path(sys.argv[1]),Path(sys.argv[2]))
