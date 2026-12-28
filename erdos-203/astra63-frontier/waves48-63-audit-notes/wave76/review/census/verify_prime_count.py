"""Independent Eratosthenes sieve checks P=50M prime census header."""
from math import isqrt

P=50_000_000
# odd n=2i+1, i=0..(P-1)//2
sieve=bytearray(b"\x01")*((P+1)//2)
sieve[0]=0
for p in range(3,isqrt(P)+1,2):
    if sieve[p//2]:
        start=(p*p)//2
        sieve[start::p]=bytes((len(sieve)-1-start)//p+1)
count=1+sum(sieve)
if count!=3_001_134:
    raise ValueError(f"Prime count mismatch: {count}")
print(f"PASS independent odd-only Eratosthenes prime count pi({P})={count}; p>3 count={count-2}")
