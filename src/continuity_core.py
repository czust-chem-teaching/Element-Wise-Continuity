#!/usr/bin/env python3
"""Element-set continuity: deterministic, dependency-free reference implementation.

Only recorded element sets of cardinality >=2 are input nodes. The formal
single-element root is not required to be observed. This is a structural
inclusion-path analysis, not chemical synthesis-path reconstruction.
"""
from __future__ import annotations
import csv
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from typing import Iterable


def canonical(parts: Iterable[str]) -> tuple[str, ...]:
    items = [str(p).strip() for p in parts if str(p).strip()]
    if len(items) != len(set(items)):
        raise ValueError(f"Repeated element in a single composition: {items}")
    if any(not (e[0].isupper() and (len(e) == 1 or (len(e) == 2 and e[1].islower())))
           for e in items):
        raise ValueError(f"Invalid elemental symbol in {items}")
    return tuple(sorted(items))


def load_compositions(filename: str | Path) -> set[tuple[str, ...]]:
    filename = Path(filename)
    compositions = []
    if filename.suffix.lower() in {'.txt', '.csv'}:
        for line_no, line in enumerate(filename.read_text(encoding='utf-8-sig').splitlines(),1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            x = canonical(line.replace('+', ',').split(','))
            if len(x) < 2:
                raise ValueError(f'{filename}:{line_no}: expected >=2 elements')
            compositions.append(x)
    else:
        raise ValueError('Expected simple comma-separated elemental composition .txt')
    if len(compositions) != len(set(compositions)):
        raise ValueError(f'{filename}: {len(compositions)-len(set(compositions))} duplicate compositions')
    return set(compositions)


def write_csv(filepath: str | Path, rows: list[dict], columns: list[str] | None = None):
    filepath=Path(filepath)
    filepath.parent.mkdir(parents=True,exist_ok=True)
    if columns is None:
        if not rows:
            raise ValueError('Specify CSV header for empty rows')
        columns=list(rows[0])
    with filepath.open('w',encoding='utf-8',newline='') as out:
        w=csv.DictWriter(out,fieldnames=columns,extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


class Analyzer:
    def __init__(self, database: Iterable[tuple[str,...]]):
        self.database=frozenset(database)

        @lru_cache(maxsize=None)
        def traceable(node: tuple[str,...]) -> frozenset[str]:
            if len(node) == 2:
                return frozenset(node)
            found=set()
            for idx in range(len(node)):
                parent=node[:idx]+node[idx+1:]
                if parent in self.database:
                    found.update(traceable(parent))
            return frozenset(found)
        self.traceable=traceable

    def parents(self, node:tuple[str,...]) -> tuple[tuple[str,...],...]:
        return tuple(node[:i]+node[i+1:] for i in range(len(node))
                     if node[:i]+node[i+1:] in self.database)

    def record(self,node:tuple[str,...]) -> dict:
        trace=self.traceable(node)
        parentcount=len(self.parents(node))
        return {
            'k':len(node),'composition':','.join(node),
            'direct_parents':parentcount,'dual_parent':int(parentcount>=2),
            'fully_traceable':int(trace==set(node)),
            'traceable_count':len(trace),
            'untraceable_elements':','.join(e for e in node if e not in trace),
        }

    def rows(self, kmin=3, kmax=7)->list[dict]:
        return [self.record(node) for node in sorted(self.database,key=lambda x:(len(x),x))
                if kmin<=len(node)<=kmax]


def summarize(records:list[dict],scope:str)->list[dict]:
    result=[]
    for k in range(3,8):
        x=[r for r in records if int(r['k'])==k]
        n=len(x)
        d=sum(int(r['dual_parent']) for r in x)
        f=sum(int(r['fully_traceable']) for r in x)
        fb=sum(int(r['dual_parent']) and not int(r['fully_traceable']) for r in x)
        result.append({'scope':scope,'k':k,'n':n,'dual_parent_count':d,
                       'complete_count':f,'broken_count':n-f,
                       'dual_parent_broken_count':fb,
                       'dual_parent_rate':d/n if n else 0.,
                       'complete_rate':f/n if n else 0.,
                       'complete_given_dual':(d-fb)/d if d else 0.})
    return result
