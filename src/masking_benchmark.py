#!/usr/bin/env python3
"""Exhaustive single-record masking of originally continuous lower-order sets.

Counts newly interrupted original 3--7 targets, including unchanged-direct-parent
interruptions. Optional candidate ranking is slower, and uses uniform tie weights.
Local rank ties are resolved using exact rational scores (Fraction).
No chemical categories or category metadata are used.
"""
from __future__ import annotations
from collections import defaultdict,deque
from fractions import Fraction
import argparse
import csv
from pathlib import Path
from continuity_core import read_compositions, traceable_elements, parents, by_order


def descendants(source, children):
    visited = set()
    pending = list(children.get(source, ()))
    while pending:
        node = pending.pop()
        if node in visited:
            continue
        visited.add(node)
        pending.extend(children.get(node, ()))
    return visited


def candidate_universe(records):
    levels = by_order(records)
    pool = defaultdict(set)
    direct_supersets = defaultdict(set)
    for k,layer in levels.items():
        if k<3 or k>5:
            continue
        for node in layer:
            for i in range(k):
                subset = node[:i] + node[i+1:]
                direct_supersets[subset].add(node)
                if subset not in records:
                    pool[k-1].add(subset)
    return pool, direct_supersets


def tie_top_k(scores, target, max_rank=20):
    correct=scores[target]
    greater=sum(score>correct for score in scores.values())
    ties=sum(score==correct for score in scores.values())
    return max(0.,min(1.,(max_rank-greater)/ties))


def benchmark(records, rank=False, limit=None, progress=200):
    levels=by_order(records)
    old_t=traceable_elements(records)
    old_parents={x:parents(x,levels.get(len(x)-1,set())) for x in records if len(x)>=3}
    children=defaultdict(set)
    for node,plist in old_parents.items():
        for par in plist:
            children[par].add(node)
    eligible=sorted((x for x in records if 2<=len(x)<=4 and len(old_t[x])==len(x)
                     and children.get(x)),key=lambda x:(len(x),x))
    if limit is not None:
        eligible=eligible[:limit]
    pool,direct_super=candidate_universe(records)
    effective=events=unchanged=unchanged_ge3=deep_count=0
    local_acc=global_acc=deep_local=deep_global=0.
    for i,deleted in enumerate(eligible,1):
        altered=records-{deleted}
        d=descendants(deleted,children)
        new_t={}
        for node in sorted(d,key=lambda x:(len(x),x)):
            seen=set()
            for par in old_parents.get(node, ()):
                if par==deleted:
                    continue
                seen.update(new_t.get(par,old_t[par]))
            new_t[node]=frozenset(seen)
        interruptions=set()
        changed_direct=set()
        for x in d:
            if not (3<=len(x)<=7 and len(old_t[x])==len(x) and len(new_t[x])!=len(x)):
                continue
            interruptions.add(x)
            if deleted in old_parents[x]:
                changed_direct.add(x)
        if not interruptions:
            continue
        effective+=1
        events+=len(interruptions)
        deep_here=interruptions-changed_direct
        unchanged+=len(deep_here)
        unchanged_ge3+=sum(len(old_parents[x])>=3 for x in deep_here)
        deep_count+=bool(deep_here)
        if rank:
            candidates=set(pool[len(deleted)])|{deleted}
            scores_local={}
            scores_global={}
            for c in candidates:
                supers=direct_super.get(c,())
                # Exact rational scores ensure mathematically identical Local
                # candidates are tied, irrespective of iteration order or
                # Python version. This follows the paper's tie convention.
                scores_local[c] = sum(
                    (Fraction(1, len(old_parents[y]) -
                                 (deleted in old_parents[y]) + 1)
                     for y in supers),
                    Fraction(0),
                )
                if len(c)==2:
                    t_c=frozenset(c)
                else:
                    union=set()
                    for par in parents(c,altered):
                        union.update(new_t.get(par,old_t[par]))
                    t_c=frozenset(union)
                c_desc=descendants(c,children) | set(supers)
                # For absent c, existing direct supersets are not edges in original
                # graph; traverse further descendants from these supersets.
                for sup in supers:
                    c_desc.update(descendants(sup,children))
                gain_t={c:t_c}
                gain=0
                for x in sorted(c_desc,key=lambda z:(len(z),z)):
                    union=set()
                    for par in old_parents[x]:
                        if par==deleted and c!=deleted:
                            continue
                        union.update(gain_t.get(par,new_t.get(par,old_t.get(par,frozenset()))))
                    if c in {x[:j]+x[j+1:] for j in range(len(x))} and c not in old_parents[x]:
                        union.update(t_c)
                    gained=frozenset(union)
                    gain_t[x]=gained
                    if (3 <= len(x) <= 7 and x in altered and
                        len(new_t.get(x,old_t[x])) < len(x) and len(gained) == len(x)):
                        gain+=1
                scores_global[c]=gain
            l=tie_top_k(scores_local,deleted)
            g=tie_top_k(scores_global,deleted)
            local_acc+=l;global_acc+=g
            if deep_here:
                deep_local+=l;deep_global+=g
        if progress and i%progress==0:
            print(f'{i}/{len(eligible)} sources checked, {effective} effective',flush=True)
    ret=dict(eligible=len(eligible),effective=effective,events=events,
             unchanged_parent_events=unchanged,unchanged_parent_ge3=unchanged_ge3,
             deep_masks=deep_count)
    if rank and effective:
        ret.update(local_top20=100*local_acc/effective,global_top20=100*global_acc/effective,
                   deep_local_top20=100*deep_local/deep_count if deep_count else None,
                   deep_global_top20=100*deep_global/deep_count if deep_count else None)
    return ret


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',default='data/compositions_103.txt')
    p.add_argument('--rank',action='store_true',help='Also calculate expensive candidate-ranking comparison')
    p.add_argument('--limit',type=int,help='First N masks for quick testing')
    p.add_argument('--assert-paper',action='store_true')
    a=p.parse_args()
    data=read_compositions(a.input)
    ans=benchmark(data,rank=a.rank,limit=a.limit)
    for k,v in ans.items():print(f'{k}: {v}')
    if a.assert_paper:
        if a.limit is not None:
            p.error('--assert-paper requires full masking (no --limit)')
        expected={ 'eligible':5801,'effective':1598,'events':5085,
                  'unchanged_parent_events':871,'unchanged_parent_ge3':252,'deep_masks':288}
        if '78' in Path(a.input).name:
            expected={'eligible':5728,'effective':1539,'events':4816,
                      'unchanged_parent_events':765,'unchanged_parent_ge3':208,'deep_masks':267}
        mismatch={k:(ans[k],v) for k,v in expected.items() if ans[k]!=v}
        if mismatch:
            raise SystemExit(f'FAIL: paper masking counts differ: {mismatch}')
        print('PASS: primary masking counts match paper.')
        if a.rank:
            # Publication values are reported to 1 decimal percentage point.
            # Check the actual unrounded output against the corresponding
            # printed value, without introducing an artificial rounding mode.
            expected_rank = (
                {'local_top20': 64.5, 'global_top20': 48.6,
                 'deep_local_top20': 76.0, 'deep_global_top20': 89.7}
                if '78' in Path(a.input).name else
                {'local_top20': 63.9, 'global_top20': 39.6,
                 'deep_local_top20': 74.9, 'deep_global_top20': 87.7}
            )
            mismatched = {key: (ans[key], value)
                          for key, value in expected_rank.items()
                          if abs(ans[key] - value) >= 0.05}
            if mismatched:
                raise SystemExit(
                    f'FAIL: ranking results disagree with paper to 1 d.p.: {mismatched}'
                )
            print('PASS: candidate-ranking percentages match paper (1 d.p.).')

if __name__=='__main__':main()
