#!/usr/bin/env python3
"""Composition-set parsing, observed parent support and elemental continuity.

There is no chemical-class metadata and no stoichiometry in this module.
Composition means a sorted tuple of distinct actual element symbols.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path
import re
from typing import Iterable

SYMBOLS = frozenset((
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn"
    " Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba"
    " La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl"
    " Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg"
    " Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split())
_PATTERN = re.compile(r"^[A-Z][a-z]?$")


def canonical(symbols: Iterable[str]) -> tuple[str, ...]:
    names = tuple(symbols)
    if len(names) != len(set(names)):
        raise ValueError(f"Repeated elements in composition: {names}")
    if not (2 <= len(names) <= 10):
        raise ValueError(f"Expected 2--10 distinct elements, found {len(names)}: {names}")
    if any(x not in SYMBOLS for x in names):
        raise ValueError(f"Invalid element symbol: {names}")
    return tuple(sorted(names))


def read_compositions(path: str | Path) -> set[tuple[str, ...]]:
    """Read one set per line, e.g. 'C,O,Sc' or 'C O Sc'. No formula parsing."""
    compositions: set[tuple[str, ...]] = set()
    with open(path, encoding="utf-8-sig") as stream:
        for lineno, raw in enumerate(stream, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            values = re.split(r"[,\s;]+", line)
            try:
                composition = canonical(values)
            except ValueError as exc:
                raise ValueError(f"{path}, line {lineno}: {exc}") from exc
            if composition in compositions:
                raise ValueError(f"{path}, line {lineno}: duplicated set {composition}")
            compositions.add(composition)
    return compositions


def by_order(records: Iterable[tuple[str, ...]]) -> dict[int, set[tuple[str, ...]]]:
    result: dict[int, set[tuple[str, ...]]] = defaultdict(set)
    for item in records:
        result[len(item)].add(item)
    return dict(result)


def parents(item: tuple[str, ...], records: set[tuple[str, ...]]) -> tuple[tuple[str, ...], ...]:
    return tuple(item[:i] + item[i + 1:] for i in range(len(item))
                 if item[:i] + item[i + 1:] in records)


def traceable_elements(records: set[tuple[str, ...]]) -> dict[tuple[str, ...], frozenset[str]]:
    """T(X): each element has a path through observed subsets down to binary."""
    traces: dict[tuple[str, ...], frozenset[str]] = {}
    levels = by_order(records)
    for k in sorted(levels):
        for x in levels[k]:
            if k == 2:
                traces[x] = frozenset(x)
            else:
                reachable: set[str] = set()
                for parent in parents(x, levels.get(k - 1, set())):
                    reachable.update(traces[parent])
                traces[x] = frozenset(reachable)
    return traces


def summary(records: set[tuple[str, ...]], low: int = 3, high: int = 9) -> tuple[list[dict], dict]:
    levels = by_order(records)
    traces = traceable_elements(records)
    rows = []
    total = full = supported = 0
    for k in range(low, high + 1):
        group = levels.get(k, ())
        count = len(group)
        complete = sum(len(traces[x]) == k for x in group)
        support = sum(len(parents(x, levels.get(k - 1, set()))) >= 2 for x in group)
        rows.append(dict(order=k, count=count, complete=complete, broken=count - complete,
                         complete_rate=complete / count if count else None,
                         dual_parent=support, dual_rate=support / count if count else None))
        total += count
        full += complete
        supported += support
    pooled = dict(count=total, complete=full, broken=total - full,
                  complete_rate=full / total if total else None,
                  dual_parent=supported,
                  dual_rate=supported / total if total else None,
                  conditional_rate=full / supported if supported else None)
    return rows, pooled


def apply_additions(records: set[tuple[str, ...]], additions: Iterable[tuple[str, ...]],
                    min_order: int = 3, max_order: int = 7) -> dict:
    original = set(records)
    before = traceable_elements(original)
    targets = {x for x in original if min_order <= len(x) <= max_order and len(before[x]) != len(x)}
    combined = original | set(additions)
    after = traceable_elements(combined)
    recovered = {x for x in targets if len(after[x]) == len(x)}
    before_parent = by_order(original)
    after_parent = by_order(combined)
    unchanged = {x for x in recovered if len(parents(x, before_parent.get(len(x)-1, set()))) ==
                 len(parents(x, after_parent.get(len(x)-1, set())))}
    return dict(before_incomplete=len(targets), restored=len(recovered),
                restored_compositions=sorted(recovered, key=lambda x:(len(x),x)),
                restored_unchanged_parent=len(unchanged))
