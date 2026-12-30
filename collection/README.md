# ChemSpider single-element collection example

**Use:** `collect_chemspider_by_element.py` (default element: Sc).

This is a reproducible **illustration of element-filtered retrieval and formula-to-set curation**, not an archived byte-identical copy of the historical database harvest. The source may change over time. It supports an element from the paper's 103-element universe (H--Lr), including *all potential in-scope partner elements*; it does not use the high-frequency/90-element partitioning used in bulk harvesting.

The collector requests ChemSpider filter IDs and molecular formula details, reduces valid formulas to sorted elemental sets, filters explicit isotope labels including D/T, unsupported formulas, and pure elements, and keeps 2--10-element compositions. It splits large searches and uses exact candidate presence checks if splitting is exhausted; **inconclusive branches raise an error rather than silently treating the results as complete**.

A checkpoint `Sc_compositions.progress.json` supports resume after interruptions; the final `Sc_compositions.txt` is only written after the pending queue is complete. A partial export is explicitly marked incomplete.

```bash
python -m pip install -r requirements.txt
python collection/collect_chemspider_by_element.py --demo
python collection/collect_chemspider_by_element.py --element Sc --keys-file /private/path/api_keys.txt
# Rerun the same command to resume after an interruption.
# Optional: export an incomplete snapshot (do NOT commit):
python collection/collect_chemspider_by_element.py --element Sc --export-partial
# Combine two fully collected local files:
python collection/merge_composition_files.py Sc_compositions.txt Ti_compositions.txt -o merged.txt
```

Authorized ChemSpider API credentials must be supplied privately; a single key suffices to start. Respect rate-limit responses. Never commit key files, checkpoint JSON, merged TXT, or collected output TXT. `.gitignore` excludes common names, but confirm with `git status`.
