#!/usr/bin/env python3
"""Audit floating-point versus exact-rational ties in masked-source Local top-20 ranking.

Put this file in src/ next to continuity_core.py and masking_benchmark.py.
It does not modify research data. No classification files or third-party packages needed.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from continuity_core import read_compositions, traceable_elements, parents, by_order
from masking_benchmark import candidate_universe, descendants, tie_top_k


def audit(records, limit=None, show_examples=12, progress=500):
    levels = by_order(records)
    old_t = traceable_elements(records)
    old_parents = {x: parents(x, levels.get(len(x) - 1, set()))
                   for x in records if len(x) >= 3}
    children = defaultdict(set)
    for node, plist in old_parents.items():
        for par in plist:
            children[par].add(node)
    eligible = sorted((x for x in records
                       if 2 <= len(x) <= 4 and len(old_t[x]) == len(x)
                       and children.get(x)), key=lambda x: (len(x), x))
    if limit is not None:
        eligible = eligible[:limit]
    pool, direct_super = candidate_universe(records)

    count_effective = count_deep = discrepancies = deep_discrepancies = 0
    float_sum = exact_sum = float_deep = exact_deep = 0.
    examples = []
    for i, deleted in enumerate(eligible, 1):
        d = descendants(deleted, children)
        new_t = {}
        for node in sorted(d, key=lambda x: (len(x), x)):
            seen = set()
            for par in old_parents.get(node, ()):
                if par == deleted:
                    continue
                seen.update(new_t.get(par, old_t[par]))
            new_t[node] = frozenset(seen)
        interruptions = {x for x in d
                         if 3 <= len(x) <= 7 and len(old_t[x]) == len(x)
                         and len(new_t[x]) != len(x)}
        if not interruptions:
            continue
        count_effective += 1
        deep_here = any(deleted not in old_parents[x] for x in interruptions)
        count_deep += bool(deep_here)

        candidates = set(pool[len(deleted)]) | {deleted}
        scores_float = {}
        scores_exact = {}
        for c in candidates:
            supers = direct_super.get(c, ())
            denominators = [len(old_parents[y]) - (deleted in old_parents[y]) + 1
                            for y in supers]
            scores_float[c] = sum(1 / den for den in denominators)
            scores_exact[c] = sum((Fraction(1, den) for den in denominators), Fraction(0))
        a = tie_top_k(scores_float, deleted)
        b = tie_top_k(scores_exact, deleted)
        float_sum += a
        exact_sum += b
        if deep_here:
            float_deep += a
            exact_deep += b
        if abs(a - b) > 1e-12:
            discrepancies += 1
            deep_discrepancies += bool(deep_here)
            if len(examples) < show_examples:
                examples.append((','.join(deleted), len(deleted), deep_here, a, b,
                                 str(scores_float[deleted]), str(scores_exact[deleted])))
        if progress and i % progress == 0:
            print(f'{i}/{len(eligible)} masks checked; effective={count_effective}', flush=True)
    if not count_effective:
        print('No effective masks; try without --limit.')
        return

    print('\n=== Local top-20 tie audit ===')
    print('eligible:', len(eligible))
    print('effective:', count_effective)
    print('deep_masks:', count_deep)
    print(f'floating_Local_all: {100 * float_sum / count_effective:.10f}%')
    print(f'exact_Local_all:    {100 * exact_sum / count_effective:.10f}%')
    print(f'floating_Local_deep: {100 * float_deep / count_deep:.10f}%' if count_deep else 'floating_Local_deep: n/a')
    print(f'exact_Local_deep:    {100 * exact_deep / count_deep:.10f}%' if count_deep else 'exact_Local_deep: n/a')
    print('different_masks:', discrepancies)
    print('different_deep_masks:', deep_discrepancies)
    if examples:
        print('\nExamples of cases whose local rank changes:')
        print('hidden_composition | order | deep | float_probability | exact_probability | float_score | exact_score')
        for x in examples:
            print(' | '.join(map(str, x)))
    else:
        print('No Local top-20 changes between floating-point and exact-rational ties.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', default='data/compositions_103.txt')
    p.add_argument('--limit', type=int, default=None)
    p.add_argument('--show-examples', type=int, default=12)
    p.add_argument('--progress', type=int, default=500)
    a = p.parse_args()
    audit(read_compositions(a.input), a.limit, a.show_examples, a.progress)


if __name__ == '__main__':
    main()
