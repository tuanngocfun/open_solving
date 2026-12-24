#!/usr/bin/env python3
"""Run in audit directory; derive independent keys then split jobs."""
import pathlib, re, hashlib, sys
base=pathlib.Path(__file__).resolve().parent
source=base/'../../src/w46/W46_S1_census_5m_6m/gcds_5m_6m_all.txt'
census=base/'../r46d1/census_ge95.tsv'
def need(x,m):
    if not x:raise SystemExit(m)
expected=[]
for line in census.read_text().splitlines():
    fields=line.split()
    need(fields and fields[0].isdigit(),'unexpected census row')
    expected.append(int(fields[0]))
need(len(set(expected))==len(expected)==1143,'invalid census registry')
rows={}
for line in source.read_text().splitlines():
    fields=line.split()
    need(len(fields)==2,'invalid GCD row')
    L,g=fields
    need(re.fullmatch('[1-9][0-9]*',L) and re.fullmatch('[1-9a-f][0-9a-f]*',g),'noncanonical')
    L=int(L)
    need(L not in rows,'duplicate GCD')
    rows[L]=g
need(set(rows)==set(expected),'GCD and independent target sets differ')
for p in [source,census]:
    print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name)
print('PASS: 1143/1143 exact independent target keys match GCD rows')
if len(sys.argv)>1:
    dst=pathlib.Path(sys.argv[1]);dst.mkdir(parents=True,exist_ok=False)
    block=32
    for i in range(0,len(expected),block):
       ids=sorted(expected)[i:i+block]
       label='shard_%02d'%(i//block)
       (dst/(label+'.targets')).write_text(''.join(f'{L}\n' for L in ids))
       (dst/(label+'.gcd')).write_text(''.join(f'{L} {rows[L]}\n' for L in ids))
    print('Prepare 36 shards; do not treat them as verified until all independent replays pass.')
