"""Verify rational incidence correction coefficients at 5 and 7, with no N cutoff."""
from fractions import Fraction as F

def check(ok, message):
    if not ok:
        raise ValueError(message)

def main():
    totals = {}
    for q, delta, kappa in ((5,F(1,5),F(4,5)), (7,F(19,100),F(12,25))):
        for law in ("uniform", "punctured", "triggered") if q==7 else ("uniform","punctured"):
            v = q-1 if law=="triggered" else q
            def square(n):
                return F(2)*max(F(n)-2*delta*v,F(0))**2/(n*(n-1))
            def loss(n):
                if law == "uniform": return 8*delta/n
                if law == "punctured": return 8*delta*q/((q+1)*(n-1))
                return 4*delta*(q-1)/(q*(n-1))
            values = [square(n)+loss(n) for n in range(2,6)]
            # For n>=6, replace n*(n-1) by n^2 and use n>=6; discard loss.
            limit = 2*max(1-2*delta*v/6,F(0))**2
            bound = min(values+[limit])
            check(bound>=kappa, f"unsafe {q}/{law} correction")
            totals[q,law]=bound
            print(q,law,"finite",list(map(str,values)),"N>=6",str(limit))
    check(totals[5,"uniform"]==F(4,5), "sharp two-line check")
    check(totals[7,"triggered"]<F(1,2), "unsafe 1/2 control should fail")
if __name__=="__main__":
    main()
