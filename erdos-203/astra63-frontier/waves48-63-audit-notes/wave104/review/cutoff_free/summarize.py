import json,pathlib
HERE=pathlib.Path(__file__).resolve().parent
lines=(HERE/'sweep.log').read_text().splitlines()
states=int(lines[0].split()[1])
rows=[]
for l in lines[1:]:
 a=l.split()
 if a[0]!='K':
  row={'L':int(a[0]),'q_min':int(a[1]),'q_cap':a[2],'curve':[]};rows.append(row)
 else:row['curve'].append({'K':int(a[1]),'B':int(a[3]),'parts':list(map(int,a[5:8])),'center_group_indices':list(map(int,a[9:]))})
for r in rows:
 curve=r['curve']
 k=max(x['K'] for x in curve if x['B']<2000)
 r['threshold']=k;r['at']=curve[k];r['first_fail']=curve[k+1]
 print(r['L'],r['q_min'],r['q_cap'],k,r['at'],r['first_fail'])
(HERE/'results.json').write_text(json.dumps({'states':states,'rows':rows},indent=2)+'\n')
