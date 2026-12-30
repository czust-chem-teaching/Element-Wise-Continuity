# The Hidden Order of Chemical Composition Space: Elemental Continuity

This repository provides the Python code and input files used for the computational analyses described in the manuscript **“The Hidden Order of Chemical Composition Space: Elemental Continuity.”**

The code analyzes recorded elemental compositions as unordered sets. Stoichiometric coefficients are ignored: for example, formulas such as `ScO`, `Sc2O3`, and `ScO2` are represented by the same elemental set, `O,Sc`, when they occur in the source records. The analysis concerns hierarchical inclusion relationships among recorded compositions; it does not represent reaction pathways, synthesis routes, or thermodynamic stability.

## Repository contents

```text
.
├── data/
│   ├── compositions_103.txt
│   ├── compositions_78.txt
│   └── excluded_25.txt
├── src/
│   ├── continuity_core.py
│   ├── calculate_continuity.py
│   ├── frequency_preserving_null.py
│   ├── masking_benchmark.py
│   ├── reproduce_repairs.py
│   └── audit_local_ties.py
├── validation/
│   └── literature_candidates.csv
├── collection/
│   ├── collect_chemspider_by_element.py
│   ├── merge_composition_files.py
│   └── README.md
├── tests/
│   ├── test_analysis.py
│   ├── test_collection.py
│   └── test_single_element_resume.py
├── requirements.txt
├── .gitignore
└── README.md
```

## Input files

- `data/compositions_103.txt`: elemental-set input for the 103-element analysis.
- `data/compositions_78.txt`: elemental-set input for the restricted 78-element analysis.
- `data/excluded_25.txt`: list of the 25 elements excluded when defining the 78-element scope.
- `validation/literature_candidates.csv`: manually curated candidate elemental sets, evidence tier, substance/formula description, and literature source. This file is an input to the literature-restoration analysis.

Each line in a composition file represents one unique set of 2–10 element symbols, for example `C,H,O` or `O,Sc`. The analysis scripts do not parse molecular formulas; they read the curated elemental-set files.

## Installation

Python 3.10 or later is recommended. From the repository root, install the dependencies:

```bash
python -m pip install -r requirements.txt
```

Run the offline test suite:

```bash
python -m unittest discover -s tests -v
```

The tests use small synthetic inputs and mocked API responses. They do not require ChemSpider credentials or make network requests. The first execution of some numerical routines may take longer because Numba compiles functions.

## Analysis programs

Run all commands from the repository root.

### 1. `src/continuity_core.py`

Shared analysis module. It reads and validates elemental-set files, organizes compositions by number of distinct elements, identifies observed immediate parent compositions, recursively determines which elements can be traced through observed subsets to the binary level, and calculates summary statistics used by the other analysis scripts. It is imported by the other programs and is not normally run directly.

### 2. `src/calculate_continuity.py`

Calculates observed elemental continuity by compositional order and for the pooled analysis ranges. It reports completely continuous compositions, incomplete compositions, and compositions with at least two observed immediate parents.

Run the manuscript-count checks for both input scopes:

```bash
python src/calculate_continuity.py --scope 103 --assert-paper
python src/calculate_continuity.py --scope 78 --assert-paper
```

An alternative input file can be specified with `--input`. An optional JSON summary can be written with `--output`; generated summaries should be kept locally rather than committed.

### 3. `src/frequency_preserving_null.py`

Runs the frequency-preserving randomization model. Within each compositional order, the procedure preserves the number of compositions and the participation frequency of every element, while randomizing element co-occurrence partners through valid set swaps. The default schedule uses eight chains and 200 retained draws per chain.

A short diagnostic run:

```bash
python src/frequency_preserving_null.py --scope 103 --chains 1 --draws 2 --verify
```

The manuscript-scale runs:

```bash
python src/frequency_preserving_null.py --scope 103 --chains 8 --draws 200
python src/frequency_preserving_null.py --scope 78 --chains 8 --draws 200
```

`--verify` checks the element-by-order frequency signature for every retained draw. By default, generated CSV and JSON summaries are written under `results/`; these are local outputs and should not be committed.

**Random-stream note:** this released sampler implements the stated frequency-preserving constraints, but its NumPy/Numba random stream is not a bit-for-bit reconstruction of the historical MT19937-64 stream. Individual randomized samples therefore need not match historical realizations exactly. Interpret Monte Carlo estimates in light of this implementation detail. Do not substitute results from a chemical-category-constrained randomization model.

### 4. `src/masking_benchmark.py`

Performs the single-record masking analysis. It examines the loss of continuity after removing an originally observed lower-order composition and counts newly interrupted target compositions. The optional ranking analysis compares local and global candidate-ranking procedures.

A short test run:

```bash
python src/masking_benchmark.py --limit 20
```

Full masking analyses:

```bash
python src/masking_benchmark.py --assert-paper
python src/masking_benchmark.py --input data/compositions_78.txt --assert-paper
```

To include the more computationally intensive ranking analysis:

```bash
python src/masking_benchmark.py --rank --assert-paper
python src/masking_benchmark.py --input data/compositions_78.txt --rank --assert-paper
```

The `--assert-paper` option checks the relevant counts against the manuscript. It must not be combined with `--limit`.

### 5. `src/reproduce_repairs.py`

Evaluates the effect of adding literature-supported candidate elemental sets to the original composition network. Candidate sets are read from `validation/literature_candidates.csv` and added cumulatively by evidence tier: `A`, then `A+B`, then `A+B+C`.

The script reports how many originally interrupted target compositions become continuous after each cumulative addition. The tier labels organize the literature evidence supplied in the validation table; the program itself does not independently verify the cited publications.

Run:

```bash
python src/reproduce_repairs.py --assert-paper
```

### 6. `src/audit_local_ties.py`

Audits whether floating-point and exact-rational tie handling changes the Local top-20 candidate-ranking results in the masking analysis.

A short diagnostic run:

```bash
python src/audit_local_ties.py --limit 20
```

A full audit using the 103-element input:

```bash
python src/audit_local_ties.py
```

The input can be changed with `--input`, for example:

```bash
python src/audit_local_ties.py --input data/compositions_78.txt
```

## Optional ChemSpider collection utilities

The programs in `collection/` demonstrate single-element retrieval and composition-file handling. They are separate from the analysis scripts.

### 1. `collection/collect_chemspider_by_element.py`

Retrieves ChemSpider records containing one user-specified element and converts molecular formulas into unique elemental sets. The collector supports target elements in the 103-element study universe (H–Lr), ignores stoichiometric coefficients, filters explicit isotope labels including D and T, excludes pure-element records and unsupported formulas, retains compositions containing 2–10 distinct elements, partitions oversized queries, and supports checkpoint-based resumption.

Offline formula-parsing demonstration (no API key required):

```bash
python collection/collect_chemspider_by_element.py --demo
```

Example live query for Sc:

```bash
python collection/collect_chemspider_by_element.py --element Sc --keys-file /private/path/api_keys.txt
```

The key file must be stored locally and contain one authorized API key per line. It must never be committed. If collection is interrupted, rerun the same command to resume from the checkpoint. The final composition file is written only after the pending query work is completed; any partial export is explicitly marked as incomplete.

This utility is an independent collection example, not a byte-identical archive of the historical database-harvesting executable. ChemSpider records and API behavior can change over time. A successful run should not be interpreted as proof that every chemically possible compound containing the target element has been recorded by ChemSpider.

### 2. `collection/merge_composition_files.py`

Merges completed single-element composition TXT files, validates their elemental sets, removes duplicates, and writes one sorted combined file.

Example:

```bash
python collection/merge_composition_files.py Sc_compositions.txt Ti_compositions.txt -o combined_compositions.txt
```

This utility merges the supplied files only; it does not retrieve additional records or establish completeness.

More detailed instructions for the collection utilities are provided in `collection/README.md`.

## Generated files and credentials

Analysis outputs, collection outputs, checkpoints, partial exports, logs, and Python/Numba cache files are generated locally. They are not required as repository inputs and should not be committed. In particular, do not commit API keys, `.env` files, collected `*_compositions.txt` files, `*.progress.json` checkpoint files, `*.partial.txt` files, generated files under `results/` or `outputs/`, Python bytecode, or Numba cache files.

Review staged files before committing:

```bash
git status --short
```

## Scope and interpretation

The computational analyses describe patterns in the supplied database-derived elemental-set inventory. A missing composition in that inventory is a missing recorded set in the analyzed data; it is not, by itself, evidence that the corresponding substance is chemically impossible, unstable, or unknown in the broader literature. Literature-based candidate additions should be evaluated against their cited sources.
