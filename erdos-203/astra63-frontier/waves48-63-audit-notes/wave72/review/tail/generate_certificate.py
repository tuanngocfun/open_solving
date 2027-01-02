"""Optional certificate generator; requires SymPy. The verifier uses stdlib alone."""
import json
from math import gcd
from pathlib import Path

from sympy import factorint

CONFIG = [(5, 311), (7, 879), (11, 2923), (13, 9933), (17, 12026), (19, 14772)]
rows = []
for q, X in CONFIG:
    orders = []
    for e in range(q*q, X, q*q):
        g = gcd(pow(2,e)-1, pow(3,e)-1)
        fac = factorint(g)
        orders.append([e, [[int(p), int(a)] for p,a in sorted(fac.items())]])
    rows.append({"q":q,"cutoff":X,"orders":orders})
Path(__file__).with_name("low_order_certificate.json").write_text(
    json.dumps(rows, indent=2)+"\n", encoding="utf-8")
