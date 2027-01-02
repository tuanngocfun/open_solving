# Wave 85 T04 independent review

**Scoped PASS; HOLD global merge.** A separately written checker, `independent_ap.py`, ran under Python 3 `-B -O` on the pinned W84 checkout and emitted `independent_ap.json`. It imports no submitting or historical checker. The source T04 also runs pinned W83 regressions; its two-moduli CRT routine checks the historical JSON result only, not a fresh GCD computation. Do not describe that particular subcheck as fresh primitive-GCD enumeration.

## Independent exact results

- Delayed AP: all 1,016 active configurations, 1,012 cancellation certificates, 8,009 mandatory terms; 4/88/920 exclusions for zero/one/two extra active labels. Unit histogram: |U|=1 (664), 2 (45), 7 (5), 8 (24), 9 (235), 10 (39).
- Four C-only constructive addition choices at k=1: (-10,-9), (-10,9), (-9,10), (9,10).
- q17: 224 distinct covers, 4,330 eligible C-only terms with nonzero modular contradiction. In addition to W85 T04 eligibility checks, verified all shape sizes, distinct bounded input/output labels, full projected coverage and recorded strict-C counts.

## New extension: one duplicate output slot cannot rescue nontrivial tilt

Assume prime q>=23, depth r>=2; m≡−1 mod q and m≠−1 mod q^r. Retain projected AP labels A=B=[−5,5], C=[k−9,9−k], D=[−k,k] for k=1..4. Allow any nonempty input fibers; by selecting a representative of each, a full cover restricts to a singleton-input cover. Each original projected output label is represented by one actual output value, except at most one additional slot, which can be a new projected label or a duplicate existing label.

The new-label case follows the existing 88 one-label and 4 zero-label impossibility certificates (inactive labels cannot cover any pair). For a duplicate output label, discard every mandatory equation involving that label. Every remaining C-only or D-only pair still requires its unique equation in the corresponding output slot modulo q^r. There are 80 duplicate cases: four k choices times 20 retained output labels (C and D counted separately). Exact rational elimination of the unaffected mandatory row coefficient vectors at m=−1 produces an integer dependency. The output independently checks cancellation over Z, generating 80 primitive integer certificates (570 terms); each yields (m+1)U≡0 mod q^r and U mod q∈{±1,±8,±9}. As U is a unit, this contradicts nontrivial tilt at any depth. The JSON contains every dependency and the exact omitted label. No unresolved duplicate case.

## Two actual additional slots suffice, and projection-only classification is not the same as multiplicity classification

For k=1, choose actual A=B=[−5,5], and C=[−8,8] ∪ {9} (or add −9). The four pairs with missing C sums have D-projections −1,0,0,1. Set D to their four actual tilted differences a+mb mod q^r. The two zero-projection values correspond to (−5,−5) and (5,5), so their difference is 10(m+1), nonzero modulo q^r because 10 is a unit. All four values are distinct and cover the missing pairs; all others are covered by C. This is an explicit all-depth nontrivial-tilt cover with one new C projected label plus one duplicated D projected label, and exactly two additional actual output slots. The independent script checked 22 representative samples, but the unit argument establishes the general scope.

Consequently exactly two extra actual output slots are necessary and sufficient for **existence** within this retained AP family when output multiplicities are allowed, assuming q>=23 and nontrivial m. This is a lower bound on any input multiplicities and an attainable bound for singleton inputs. It does not classify all two-slot multiplicity possibilities or guarantee all input-lift assignments. The old four-family theorem and count 4(q^(r−1)−1) remain correct only for singleton outputs per projection and two added distinct projected labels. This does not extend to arbitrary replacement of old projected labels, other shapes, actual-prime assignments, or global Erdős claims.

Replay:
```sh
python3 -B -O independent_ap.py --repo CHECKOUT --out independent_ap.json
```
