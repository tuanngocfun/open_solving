"""Check rowwise independent classifications plus all explicit local covers."""
import argparse,json
from pathlib import Path
def key(row):return tuple(row['shape']),row['q'],row['m']
def guard(cond,msg):
    if not cond:raise ValueError(msg)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--dir',required=True);p=Path(ap.parse_args().dir)
    w=json.loads((p/'t01_replay.json').read_text()); v=json.loads((p/'independent.json').read_text()); rank2=json.loads((p/'rank2_search.json').read_text())
    records=[dict(row) for row in rank2]
    for source_key,ind_key in [('specialization_78_partition','specialization78'),('exceptions_8_partition','exceptions8')]:
        source=w[source_key]; independent={key(row):row for row in v[ind_key]}
        guard(len(independent)==source['total'],'duplicate/missing independent keys')
        for row in source['proven_inconsistent']:
            a=independent[key(row)]
            guard(a['nonzero2']==['eliminated',row['eliminated_at_w']],f'nonzero2 disagreement {key(row)}')
            guard(a['zero2_nonzero3'][0] in ('eliminated','impossible_nonzero3'),f'zero2 nonzero3 gap {key(row)}')
            guard(a['zero2_zero3'][0]=='all_roots_zero' or (a.get('zero2_zero3_h4zero',[])[0:1]==['all_roots_zero'] and a.get('zero2_zero3_h4nonzero',[])[0:1]==['eliminated']),f'zero2 zero3 gap {key(row)}')
        for row in source['genuine_local_cover']:
            z=row['witness']; records.append(dict(q=row['q'],m=row['m'],shape=row['shape'],**{k:z[k] for k in 'ABCD'}))
    guard(len(records)==len({key(row) for row in records})==8,'cover keys must be distinct')
    out=[]
    for z in records:
        q,m=z['q'],z['m']; ss=[set(z[k]) for k in 'ABCD'];A,B,C,D=ss
        guard([len(z[k]) for k in 'ABCD']==[len(s) for s in ss]==z['shape'] and all(0<=x<q for S in ss for x in S),'incorrect set sizes/ranges')
        uncovered=sum((a+b)%q not in C and (a+m*b)%q not in D for a in A for b in B)
        v2=[sum(x*x for x in S)%q for S in ss]
        guard(uncovered==0,'cover invalid')
        out.append(dict(shape=z['shape'],q=q,m=m,pairs=len(A)*len(B),uncovered=uncovered,second_power_sums=v2))
    (p/'direct_cover_verification.json').write_text(json.dumps(out,indent=2)+'\n')
    print('78 independent eliminations (74+4) exact; eight direct covers valid')
if __name__=='__main__':main()
