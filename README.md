# Element-Wise Continuity in Chemical Composition Space

Reproducibility materials for the study of element-wise continuity in recorded chemical composition space. This repository contains the elemental-set data, chemical-category metadata, Python analysis programs, and literature-evidence inputs used to reproduce the principal analyses. **Precomputed outputs are not included.**

## Files and their roles

| File | Description |
|---|---|
| `data/compositions_103.txt` | 17,649 unique elemental sets involving 103 elements. |
| `data/compositions_78.txt` | 17,242 elemental sets restricted to the nested 78-element scope. |
| `data/excluded_25.txt` | The 25 elements excluded from the 78-element subset. |
| `data/metadata_103_rarelocked.csv` | Chemical categories for the 103-element principal randomization; 25 less-represented elements have separate fixed categories. |
| `data/metadata_78_finechem.csv` | Chemical categories for the 78-element principal randomization. |
| `data/metadata_103_familymobile.csv` | Alternative categories for the rare-element mobility sensitivity analysis. |
| **`src/continuity_core.py`** | **Shared deterministic module:** parses and canonicalizes elemental sets; finds recorded immediate parents; recursively determines binary-rooted traceable elements; calculates dual-parent coverage, continuity summaries, and CSV output. **It is imported by the next two programs and is not run separately.** |
| `src/calculate_continuity.py` | Entry-point script for the observed continuity rates and lists of interrupted compositions. |
| `src/reproduce_repairs.py` | Entry-point script for tier-sensitive (A, A+B, A+B+C) literature-guided restoration. |
| `src/strict_randomization.py` | Entry-point script for chemically constrained randomization and sensitivity analyses; uses NumPy and Numba. |
| `validation/literature_candidates.csv` | Sixteen candidate elemental sets with literature sources and evidence categories. |
| `requirements.txt` | Dependencies required by the randomization program. |

### Program structure

```text
calculate_continuity.py ─┐
                         ├──> continuity_core.py (shared functions)
reproduce_repairs.py ────┘

strict_randomization.py         (self-contained randomization program)
```

All commands below assume that the current working directory is the **repository root**.

## Installation

Python 3.10 or newer is recommended. The deterministic continuity and restoration scripts use the standard library; randomization additionally requires NumPy and Numba.

```bash
python -m pip install -r requirements.txt
```

## Reproducing the paper's results

**1. Observed continuity and missing paths**

```bash
python src/calculate_continuity.py --assert-paper
```

For recorded ternary-to-septenary compositions, the expected complete continuity counts are **14,294 / 14,848 (96.2689%)** for the 103-element scope and **14,129 / 14,596 (96.8005%)** for the nested 78-element scope. The numbers of interrupted compositions with at least two immediate parents are 75 and 35, respectively.

**2. Literature-guided restoration**

```bash
python src/reproduce_repairs.py --assert-paper
```

The candidate additions restore complete continuity in **19** original compositions under evidence tier A, **32** under A+B, and **36** under A+B+C. These are changes to the traceability of *existing recorded elemental sets*, not new-compound discoveries.

**3. Principal chemically constrained randomization**

```bash
python src/strict_randomization.py --scope 103
python src/strict_randomization.py --scope 78
```

Default settings are eight chains with 200 retained draws per chain, burn-in of nine eligible-position counts, and a sampling interval of one eligible-position count. Fixed seeds and the original chemical-category files are selected automatically for each scope.

| Scope | Observed complete continuity | Expected random mean | Expected random dual-parent rate |
|---|---:|---:|---:|
| 103 elements | 96.2689% | 93.0164% | 93.3963% |
| 78 elements | 96.8005% | 93.5360% | 93.6646% |

The principal randomization preserves the number of compositions at each order, each element's frequency at that order, the chemical-category signature of each composition, and uniqueness of elemental sets. For the 103-element principal analysis, the 25 less-represented elements are fixed to separate categories. An alternative 103-element classification is provided for the sensitivity analysis.

**4. Optional sensitivity analyses**

```bash
# Preserve every observed binary set
python src/strict_randomization.py --scope 103 --mode finechem_fixed_binary --chains 8 --draws 200 --seed 2026112501
python src/strict_randomization.py --scope 78 --mode finechem_fixed_binary --chains 6 --draws 200 --seed 2026112502

# Preserve the positions of C and H
python src/strict_randomization.py --scope 103 --mode lockCH --chains 6 --draws 160 --seed 2026112301
python src/strict_randomization.py --scope 78 --mode lockCH --chains 6 --draws 160 --seed 2026112302

# Keep all lower-order composition sets fixed while randomizing the target order
python src/strict_randomization.py --scope 103 --mode target5 --chains 5 --draws 160 --seed 2026112508

# Alternative classification of the 25 less-represented elements
python src/strict_randomization.py --scope 103 --mode fine --metadata data/metadata_103_familymobile.csv --chains 6 --draws 160 --seed 2026112201
```

The target-layer option is available for `target4`, `target5`, `target6`, and `target7`; these analyses do not individually match the immediate-parent count of every target composition. Use `--help` to see all arguments.

## Output files

The programs create their own outputs in `results/` (including CSV tables and JSON summaries). The directory is excluded by `.gitignore`: **you do not need to upload generated results to the repository.** Keep the original source data, metadata, candidate table, and Python scripts unchanged when reproducing the reported results.

## Interpretation and data rights

- The 103-element and 78-element scopes are nested subsets of one dataset, not independent database replications.
- Element-set inclusion paths are structural relationships, not observed reactions or feasible synthesis pathways.
- Evidence tiers A/B/C reflect different degrees and kinds of experimental support.
- **The redistribution rights for the source-derived composition files have not yet been confirmed. Keep the repository private until licensing and provenance have been verified.**
