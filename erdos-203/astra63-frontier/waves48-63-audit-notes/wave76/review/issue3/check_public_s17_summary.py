#!/usr/bin/env python3
"""Reconcile ALL public S17 archived summary rows by exact fractions; no private queues."""
import csv,sys,hashlib
from pathlib import Path
from fractions import Fraction as F
from collections import Counter

def need(ok,msg):
    if not ok: raise RuntimeError(msg)
base=Path(sys.argv[1])
a=base/'wave67/provenance-w64/selected/wave_64/w64_s4/s17_in95_100_sb_w64.tsv'
b=base/'wave69/source/04_track_b_s17_191_audit_and_s18_batch40/s17_191_audit_summary.tsv'
need(hashlib.sha256(a.read_bytes()).hexdigest()=='f0fcd20667cf9ce3860e7fa59dbbe25c1781e94f5d0f56f3dd5c0150a0b0bdfc','archive ref pin')
print('reference SHA256',hashlib.sha256(a.read_bytes()).hexdigest())
print('summary SHA256',hashlib.sha256(b.read_bytes()).hexdigest())
x=list(csv.DictReader(a.read_text().splitlines(),delimiter='\t'))
y=list(csv.DictReader(b.read_text().splitlines(),delimiter='\t'))
need(len(x)==len(y)==len({r['L'] for r in x})==191,'size')
need([r['L'] for r in x]==[r['L'] for r in y],'ordered unique row keys')
c=Counter()
for r,s in zip(x,y):
    n=r['L'];ref_qs=F(r['qS']);ref_qr=F(r['qR']);qr=F(s['exact_qR']);qt=F(s['exact_qTot'])
    need(r['closed']==s['exact_closed']=='1' and ref_qs+ref_qr==F(r['qTot'])<1 and ref_qs+qr==qt<1,('closure',n))
    need(int(s['ref_nz'])==int(r['nz']) and int(s['ref_tcap'])==int(r['tcap']) and F(s['ref_qR'])==ref_qr,('ref fields',n))
    need(0<=qr<=ref_qr and F(s['qR_diff'])==ref_qr-qr and 0<=int(s['exact_nz'])<=int(s['exact_tcap']),('qR delta',n))
    identical=(int(s['exact_nz']),int(s['exact_tcap']),qr)==(int(r['nz']),int(r['tcap']),ref_qr)
    need(s['status']==('EXACT_9' if identical else 'STRICTLY_CONSERVATIVE'),('status mismatch',n))
    c[s['status']]+=1
print('PASS 191/191 ordered unique rows; exact arithmetic, conservative deltas, status labels',dict(c))
