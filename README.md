# Element-wise continuity — reproducible paper data and Python programs

**This is the minimal Python-only, no-precomputed-results repository.** It contains the
original 17,649/17,242 elemental sets, the actual *archived* fine-chemical
category maps, the verified binary-rooted continuity and literature-restoration
programs, and a Python/Numba port of the **original C++ random sampler**.

The port uses the **original `mt19937_64` sequence, modulo selection, chain seeds,
row and category ordering, rejection tests, full burn-in, and all arity-2-to-10
state updates**. Its sampled CSV rows are identical to the archival C++ output;
the full comparison was performed prior to this minimal release. The original C++ source is not distributed
because the verified Python implementation is sufficient to reproduce the results.

## Contents

| File | Purpose |
|---|---|
| `data/compositions_103.txt` | The 17,649 original unique elemental sets; 103 elements |
| `data/compositions_78.txt` | The nested 17,242 sets using 78 retained elements |
| `data/excluded_25.txt` | Elements omitted in the nested subset |
| `data/metadata_103_rarelocked.csv` | Original 103-element finechem map, with 25 rare classes frozen |
| `data/metadata_78_finechem.csv` | Original 78-element finechem map |
| `data/metadata_103_familymobile.csv` | Original family-movable sensitivity-map |
| `src/continuity_core.py` | Reusable deterministic continuity calculations |
| `src/calculate_continuity.py` | Observed numbers, parent supports and broken records |
| `src/reproduce_repairs.py` | Evidence-tier A/B/C restoration (19/32/36) |
| `src/strict_randomization.py` | **Exact Python/Numba reproduction** of C++ null model |
| `validation/literature_candidates.csv` | 16 evidence-tiered literature candidates |

## Setup

Python >=3.10; NumPy and Numba are needed **only for the randomization**:

```bash
python -m pip install -r requirements.txt
```

## Deterministic results

```bash
python src/calculate_continuity.py --assert-paper
python src/reproduce_repairs.py --assert-paper
```

Expected results: 103-element orders 3–7: 14,294 / 14,848 (96.2689%) fully
traceable, 75 dual-parent-supported but interrupted; 78-element: 14,129 /
14,596 (96.8005%), 35 similarly interrupted. Literature candidate additions
restore 19 (tier A), 32 (A+B), or 36 (A+B+C) original compositions.

## Reproduce the **historical manuscript** randomized means

```bash
python src/strict_randomization.py --scope 103
python src/strict_randomization.py --scope 78
```

Both commands default to the original **8 chains × 200 draws**, **burn-in = 9 ×
number of eligible element positions**, **spacing = 1 × eligible positions**,
and precisely recovered chain seeds:

- 103: `2026112101 + 1000003 × (chain_index, starting at 1)`
- 78: `2026112102 + 1000003 × (chain_index, starting at 1)`

Expected pooled means over orders 3–7:

| Scope | Observed continuity | C++ original / exact Python null mean | Null dual-parent mean |
|---|---:|---:|---:|
| 103 | 96.2689% | 93.0164% | 93.3963% |
| 78 | 96.8005% | 93.5360% | 93.6646% |

Unlike the previously distributed reconstruction, this version uses the **exact
archival finechem categories**; it does **not** use approximated electronegativity
bins. The default randomization writes CSV and JSON under `results/randomization/`,
which is ignored by Git and should not be committed.

## Other published null controls

The same Python program also implements the original command-line modes.
To reproduce paper sensitivity analyses, use the archived settings:

```bash
# Hold all binary compositions fixed
python src/strict_randomization.py --scope 103 --mode finechem_fixed_binary --chains 8 --draws 200 --seed 2026112501
python src/strict_randomization.py --scope 78 --mode finechem_fixed_binary --chains 6 --draws 200 --seed 2026112502

# Freeze C and H in each original record
python src/strict_randomization.py --scope 103 --mode lockCH --chains 6 --draws 160 --seed 2026112301
python src/strict_randomization.py --scope 78 --mode lockCH --chains 6 --draws 160 --seed 2026112302

# Freeze all original layers below target k (repeat k=4,5,6,7)
python src/strict_randomization.py --scope 103 --mode target5 --chains 5 --draws 160 --seed 2026112508
python src/strict_randomization.py --scope 78 --mode target5 --chains 5 --draws 160 --seed 2026112483

# 25 rare elements may exchange by periodic family (different null)
python src/strict_randomization.py --scope 103 --mode fine --metadata data/metadata_103_familymobile.csv --chains 6 --draws 160 --seed 2026112201
```

For target `k`, the source manifest uses `seed=2026112400 + scope + k`.
Only the specified target order is interpreted; lower-layer sets stay fixed.

## Scientific and sharing limitations

- Two elemental scopes are nested samples from the **same** database; they are
  not independent external replication datasets.
- A recorded subset chain is **not** a reaction or feasible synthesis route.
- Fixed-binary and fixed-parent controls are separate randomization protocols.
  These controls do **not** fix the individual parent count for each target record.
- Literature tier A/B/C entries have different levels of experimental evidence;
  restoration concerns the *structural status of original records*.
- **Redistribution rights for source-derived composition data are not yet
  confirmed. Keep the repository private until their licensing is verified.**
- Results created locally in `results/` are intentionally omitted; this is a
  code+data repository, not a precomputed-results archive.
