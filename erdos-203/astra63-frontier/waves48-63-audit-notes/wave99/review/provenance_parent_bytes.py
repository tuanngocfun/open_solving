"""Byte-level W92 reference evidence and finite ledger partition (not proof replay)."""
import hashlib,json,subprocess,sys
from pathlib import Path
repo=Path(sys.argv[1])
d=repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave92/review'
head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=repo,text=True).strip()
pins={'join.json':'4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582','direction.json':'7695b927bfd27902624763ac657b7b0f4659c44480526a40b497c86c39417f96','fold.tsv':'631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9','batch.tsv':'631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9'}
hashes={n:hashlib.sha256((d/n).read_bytes()).hexdigest() for n in pins}
j=json.loads((d/'join.json').read_text())
ids=j['ids'];s={k:set(v) for k,v in ids.items()}
disjoint=lambda a,b: not (a&b)
partitions={
'no_duplicates':all(len(ids[k])==len(v) for k,v in s.items()),
'counts_match':all(j['counts'][k]==len(v) for k,v in s.items()),
'canonical_partition':disjoint(s['finite_union'],s['remaining']) and s['canonical']==s['finite_union']|s['remaining'],
'inherited_canary_partition':disjoint(s['inherited'],s['canary']) and s['finite_union']==s['inherited']|s['canary'],
'remaining_partition':disjoint(s['unverified_claims'],s['outside_claims']) and s['remaining']==s['unverified_claims']|s['outside_claims'],
}
r=json.loads((d/'direction.json').read_text())
batch=j['batches']
batch_rows=[int(l.split('\t')[0]) for l in (d/'batch.tsv').read_text().splitlines()]
partitions.update({
'direction_matches_ordered_1a':[v['L'] for v in r['rows']]==batch['1A'],
'batch_rows_match_1a':len(batch_rows)==len(set(batch_rows))==8 and set(batch_rows)==s['canary']==set(batch['1A']),
'all_batch_ids_partition_claims':set().union(*map(set,batch.values()))==s['canary']|s['unverified_claims'] and sum(map(len,batch.values()))==61,
'batch_keys_ordered':list(batch)==['1A','1B','1C','tail'],
'largest_prime_count':len(j['largest_prime'])==61,
})
report={'scope':'Byte-level authenticated parent references and internal ledger partition; not mathematical proof replay or historic cohort recovery.',
'parent_head':head,'parent_match':head=='38021833ceb0e06531bf9191089b47d2d1738814','hashes':hashes,'all_hashes_match':hashes==pins,
'partition_checks':partitions,'counts':j['counts'],'batch_counts':{k:len(v) for k,v in batch.items()}}
print(json.dumps(report,indent=2,sort_keys=True))
