# Reproducibility & Source Package: Erdős Problem #203 Preprint

**Author:** Nguyen Tuan Ngoc ([ORCID: 0009-0002-8306-6269](https://orcid.org/0009-0002-8306-6269)).

This directory contains the complete LaTeX source (`main.tex`), standalone figure-generation scripts (`generate_fig1.py`, `generate_fig2.py`, `generate_fig3.py`, `generate_fig4.py`), verified diagnostic data (`data/delete_23_47_71.log`, `data/schedule.tsv`), and pre-rendered vector figures (`fig1_transverse_intersection.pdf`, `fig2_stage_charges.pdf`, `fig3_hybrid_and_gates.pdf`, `fig4_cube40_and_stage7.pdf`).

The versioned companion proof notes in the pinned commits of `https://github.com/tuanngocfun/open_solving` (`erdos-203/`) form part of the complete proof alongside `main.tex`.

For a worked example, statement boundaries, and a suggested reading order, see the [reader’s guide](../READING_GUIDE.md). The [readability revision](Erdos203_Preprint_v9_Reading_Revision.pdf) builds from the current source, while the [submitted v9 PDF](Erdos203_Preprint_v9_ORCID.pdf) remains a separate snapshot. The edits introduce no new mathematical claims or certificates.

## 1. Building Figures and PDF Locally

- **Python dependencies (figures):** Python 3, `numpy`, `matplotlib`
- **Primary LaTeX engine:** `pdfLaTeX` (TeX Live; builds the current readability revision; Tectonic also compiles cleanly with font-substitution pagination differences)

```bash
# 1. Regenerate all four vector figures (also independently verifies the 13-prime spanning tree fractions)
python3 generate_fig1.py
python3 generate_fig2.py
python3 generate_fig3.py
python3 generate_fig4.py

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
python3 -B -S erdos-203/combined-screen/tools/verify_primitive_unit_shifts.py /tmp/erdos203_weighted_wheel
python3 -B -S erdos-203/combined-screen/tools/verify_primitive_conditional71.py /tmp/erdos203_weighted_wheel
```

### Track 2 — Mod-36 Cardinality & Order Obstructions (commit `3696c5e`)

```sh
python3 -B -S erdos-203/combined-screen/tools/verify_mod36_cardinality1200.py
python3 -B -S erdos-203/combined-screen/tools/verify_mod36_hybrid1200.py
python3 -B -S erdos-203/combined-screen/tools/verify_mod36_order35000.py
python3 erdos-203/combined-screen/tools/verify_mod36_smooth53.py --full
```

### Track 1 additions — v9 (Theorems 1.2–1.3 and Corollary 1.4)

Use the frozen frontier at [864d38c4b5d4aba00b87083fc60b0355553af595](https://github.com/tuanngocfun/open_solving/tree/864d38c4b5d4aba00b87083fc60b0355553af595/erdos-203/astra63-frontier).
The proof and certificate links in Appendix C distinguish the individual pins. Start in `erdos-203/astra63-frontier`:

```sh
# Details and prerequisites for regenerating the predecessor pair ledger: three-nonfull.md
(cd ../.. && sh erdos-203/astra63-frontier/replay_three_nonfull.sh)
python3 -B -S verify_four_nonfull.py
python3 -B -S verify_hybrid_four_nonfull.py
(cd odd-index-two && sh replay.sh)
python3 -B -S even-index-two/check_cube40.py
(cd stages-five-seven && python3 -B -S verify_stage5.py && python3 -B -S check_family.py)
```

The odd-index-two shell command builds the C++ wheel and checks a fresh log. Its Python post-check can also use an existing full replay directory; a post-check by itself is not a fresh replay. This certificate has fixed suffix threshold 3/10 above 499, unlike the old fixed-schedule diagnostic. The new pre-deduction value 1.0773512734602971 must not be substituted for the historical 1.076409970. The stage-5/7 finite plotting data are descriptive comparisons of separately tightened upper charges, not an exclusion of the entire even-order branch.

The figure script numbers follow filenames for reproducibility, not the numerical order in which the figures now appear in the paper. The two new figures are `fig3_hybrid_and_gates.pdf` and `fig4_cube40_and_stage7.pdf`; `fig2_stage_charges.pdf` is the older diagnostic in Appendix B.

## 3. Pinned Evidence & Expected Exact Outputs

| Result | Model | Pinned commit | Verification method & expected exact output |
| :--- | :--- | :--- | :--- |
| Earlier $\ge 2$ non-full-order primes | Finite pure | `d4597fd` | Companion proof note `PRIMITIVE_CONDITIONAL71.md` + exact C++ integer arithmetic ($10^{16}$ scale): conditional $p=71$ full-order union bound `9933157370969393 / 10^16 < 1` (trigger cap `20/71`). Separate sanity check: 1,000 example fibres (not theorem verification). |
| Full-order family exclusion | Finite pure | `dcf245f` | Companion proof note `PRIMITIVE_UNIT_SHIFTS.md` + exact integer mod-840 wheel replay (analytic stages $503 \le q \le 997$, 36,864 unit shifts after $q=997$): `0.9705983506762959 < 1`; $`\{2,3\}`$-base `0.569444984779096` (finite 13-prime tree `3825683/6718464`). |
| Theorem 1.5 (pure, $\ge 1{,}200$ primes) | Finite pure | `3696c5e` | Companion note `MOD36_CARDINALITY1200.md` + exact rational replay on the unpeeled 5,713-row table with largest-coordinate-first ordered line deletion, analytic tail, and 1,199-prime budget. |
| Theorem 1.5 (hybrid, $\ge 1{,}200$ primes) | Specified polynomial-coset hybrid | `3696c5e` | Companion note `MOD36_HYBRID1200.md` + exact rational replay isolating noncube and cube power-residue cases under the Capelli binomial-coset specification. |
| Theorem 1.6(a) ($e_p \le 35{,}000$) | Finite pure | `3696c5e` | Companion note `ORDER35000_MOD36.md` + exact rational replay across all 12 anchor orbits (5,713 primes, 2-round reverse peeling): `0.961318584788 < 1`. |
| Theorem 1.6(b) ($53$-smooth, $e_p \le 100{,}000$) | Finite pure | `3696c5e` | Companion note `SMOOTH_53_MOD36.md` + exact rational replay on the raw 2,506-prime pool (10,503 GCD indices, rational line deletion): `0.982461579496 < 1`. |
| Earlier $43$-smooth boundary | Pure / limited Lean bridges | `91713bf` | `binomial-hybrids/README.md`: earlier reviewed result is bounded pure exclusion; Lean 4 checks selected bridges and finite arithmetic only, not an end-to-end proof of either the pure or hybrid 43-smooth theorem. |

## 4. Pinned Replay Outputs vs. Independent Recomputation (`vcmt52`)

- **Pinned `3696c5e` replays (primary bounds cited in paper):** pure 1,199-prime `0.991265963770 < 1`, noncube hybrid `0.991267629940 < 1`, cube hybrid `0.948316868427 < 1` (rounded up to 6 decimals: `0.948317`), order-35,000 `0.961318584788 < 1`, 53-smooth `0.982461579496 < 1`.
- **Independent PARI/GP recomputation (`vcmt52`):** `https://erdosproblemaday.com/submission/vcmt52` rebuilt both prime pools from scratch and obtained `0.991265963069` (pure), `0.991267629524` (noncube hybrid), and `0.948316318308` (independently renormalized cube hybrid), matching all 12 orbit fractions for order-35,000 and 53-smooth. This automated review relies on `y5pmzf` for the hybrid model, does not replace human refereeing or Lean formalization, and is separate from the Track 1 theorem at `d4597fd`.
