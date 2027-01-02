# W107 preflight council: actual local covers, not a ledger closure

All48 file hash e6016e5f724cd3ed447c5386182fb8dc9942ed7a5bdf701c7155c54bde9bb8fb, pinned commit 8fe3586c3dde19ea56c2dbac2525bb12e5bdc358. Each row/q/m/tuple is matched uniquely to w7_w8_verifications.

Independent oracle does NOT import the specialist code. For q13 and b11, normalize the two missing B points to {0,1} by affine rescaling y and x (with induced affine maps on C,D); then enumerate every raw A subset, without A-translation symmetry. Enumerate excluded D subsets (size q-d), rather than excluded C. For each v in excluded D invert y=(v-x)/m; all surviving points y in B force u=x+y into C. Distinct x give distinct u since m!=1. Union bitmasks, count required C and check against c. If <=c, the case gives a cover (pad C if needed); positive witnesses also checked pointwise.

- Row4 q13,m2: 1,226,940 raw (A,excluded D) cases, 13 positives, minimum c=7. Explicit A={0,1,3,4}, B={2,...,12}, C={2,3,7,8,9,10,11}, D={7,...,12}, verified for every point.
- Row48 q13,m3 and m9: 22,308 raw cases each, zero positives, min required C=11>10. Excludes both LIVE_W8_SURV *local configurations* given the actual two-direction cover interpretation.
- Both modes Python -B and -BO returned byte-identical JSON.
- This does NOT prove global arithmetic transfer or close Issue4, nor is it a replay of the missing W107 ZIP.

Replay: python3 -B check.py and python3 -BO check.py, checkout at ../domain/repo required.
