# Reproducibility & Source Package: Erdős Problem #203 Preprint

**Author:** Nguyen Tuan Ngoc ([ORCID: 0009-0002-8306-6269](https://orcid.org/0009-0002-8306-6269)).

This directory contains the complete LaTeX source (`main.tex`), standalone figure-generation scripts (`generate_fig1.py`, `generate_fig2.py`), verified diagnostic data (`data/delete_23_47_71.log`, `data/schedule.tsv`), and pre-rendered vector figures (`fig1_transverse_intersection.pdf`, `fig2_stage_charges.pdf`).

The versioned companion proof notes in the pinned commits of `https://github.com/tuanngocfun/open_solving` (`erdos-203/`) form part of the complete proof alongside `main.tex`.

## 1. Building Figures and PDF Locally

- **Python dependencies (figures):** Python 3, `numpy`, `matplotlib`
- **Primary LaTeX engine:** `pdfLaTeX` (TeX Live; produces the canonical 14-page PDF; Tectonic also compiles cleanly with font-substitution pagination differences)

```bash
# 1. Regenerate both vector figures (also independently verifies the 13-prime spanning tree fractions)
python3 generate_fig1.py
python3 generate_fig2.py

# 2. Compile the preprint PDF with pdfLaTeX
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

## 2. Exact Theorem Replay Commands

Run from the root of a checkout of `https://github.com/tuanngocfun/open_solving` at the indicated pinned commits.

### Track 1 — Structural & Full-Order Obstructions (commit `d4597fd`)

Build the C++ integer wheel binary once, then execute both verifiers:

```sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror \
  erdos-203/combined-screen/tools/verify_primitive_residue_wheel.cpp \
  -o /tmp/erdos203_weighted_wheel
python3 -S -O erdos-203/combined-screen/tools/verify_primitive_unit_shifts.py /tmp/erdos203_weighted_wheel
python3 -S -O erdos-203/combined-screen/tools/verify_primitive_conditional71.py /tmp/erdos203_weighted_wheel
```

### Track 2 — Mod-36 Cardinality & Order Obstructions (commit `3696c5e`)

```sh
python3 -S -O erdos-203/combined-screen/tools/verify_mod36_cardinality1200.py
python3 -S -O erdos-203/combined-screen/tools/verify_mod36_hybrid1200.py
python3 -S -O erdos-203/combined-screen/tools/verify_mod36_order35000.py
python3 erdos-203/combined-screen/tools/verify_mod36_smooth53.py --full
```

## 3. Pinned Evidence & Expected Exact Outputs

| Result | Model | Pinned commit | Verification method & expected exact output |
| :--- | :--- | :--- | :--- |
| Theorem 1.2 ($\ge 2$ non-full-order primes) | Finite pure | `d4597fd` | Companion proof note `PRIMITIVE_CONDITIONAL71.md` + exact C++ integer arithmetic ($10^{16}$ scale): conditional $p=71$ full-order union bound `9933157370969393 / 10^16 < 1` (trigger cap `20/71`). Separate sanity check: 1,000 example fibres (not theorem verification). |
| Full-order family exclusion | Finite pure | `dcf245f` | Companion proof note `PRIMITIVE_UNIT_SHIFTS.md` + exact integer mod-840 wheel replay (analytic stages $503 \le q \le 997$, 36,864 unit shifts after $q=997$): `0.9705983506762959 < 1`; $\{2,3\}$-base `0.569444984779096` (finite 13-prime tree `3825683/6718464`). |
| Theorem 1.3 (pure, $\ge 1{,}200$ primes) | Finite pure | `3696c5e` | Companion note `MOD36_CARDINALITY1200.md` + exact rational replay on the unpeeled 5,713-row table with largest-coordinate-first ordered line deletion, analytic tail, and 1,199-prime budget. |
| Theorem 1.3 (hybrid, $\ge 1{,}200$ primes) | Specified polynomial-coset hybrid | `3696c5e` | Companion note `MOD36_HYBRID1200.md` + exact rational replay isolating noncube and cube power-residue cases under the Capelli binomial-coset specification. |
| Theorem 1.4(a) ($e_p \le 35{,}000$) | Finite pure | `3696c5e` | Companion note `ORDER35000_MOD36.md` + exact rational replay across all 12 anchor orbits (5,713 primes, 2-round reverse peeling): `0.961318584788 < 1`. |
| Theorem 1.4(b) ($53$-smooth, $e_p \le 100{,}000$) | Finite pure | `3696c5e` | Companion note `SMOOTH_53_MOD36.md` + exact rational replay on the raw 2,506-prime pool (10,503 GCD indices, rational line deletion): `0.982461579496 < 1`. |
| Earlier $43$-smooth boundary | Pure / limited Lean bridges | `91713bf` | `binomial-hybrids/README.md`: earlier reviewed result is bounded pure exclusion; Lean 4 checks selected bridges and finite arithmetic only, not an end-to-end proof of either the pure or hybrid 43-smooth theorem. |

## 4. Pinned Replay Outputs vs. Independent Recomputation (`vcmt52`)

- **Pinned `3696c5e` replays (primary bounds cited in paper):** pure 1,199-prime `0.991265963770 < 1`, noncube hybrid `0.991267629940 < 1`, cube hybrid `0.948316868427 < 1` (rounded up to 6 decimals: `0.948317`), order-35,000 `0.961318584788 < 1`, 53-smooth `0.982461579496 < 1`.
- **Independent PARI/GP recomputation (`vcmt52`):** `https://erdosproblemaday.com/submission/vcmt52` rebuilt both prime pools from scratch and obtained `0.991265963069` (pure), `0.991267629524` (noncube hybrid), and `0.948316318308` (independently renormalized cube hybrid), matching all 12 orbit fractions for order-35,000 and 53-smooth. This automated review relies on `y5pmzf` for the hybrid model, does not replace human refereeing or Lean formalization, and is separate from the Track 1 theorem at `d4597fd`.
