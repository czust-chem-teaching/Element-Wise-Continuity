#!/usr/bin/env python3
"""Frequency-preserving set-swapping null, WITHOUT chemical-category files.

Maintains, at every order k: number of unique k-sets and element frequencies.
Uses eight chains / 200 saved states by default, with configurable settings.
This is a fresh implementation; MT19937 seeding of NumPy/Numba is NOT the
paper's historical MT19937-64 bit stream. Check null estimates against SI.
"""
from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
import sys
import numpy as np

try:
    from numba import njit, types
    from numba.typed import Dict
except ImportError as exc:
    raise SystemExit("Install required packages: python -m pip install -r requirements.txt") from exc

from continuity_core import read_compositions, by_order, summary


@njit(cache=True)
def mix_layer(matrix, lo, hi, seen, steps, seed):
    """Exchange distinct elements between same-order records; reject duplicates."""
    np.random.seed(seed)
    n, k = matrix.shape
    accepted = 0
    one = np.uint64(1)
    for _ in range(steps):
        i = np.random.randint(n)
        j = np.random.randint(n - 1)
        if j >= i:
            j += 1
        # Select a uniformly from X\Y, b uniformly from Y\X.
        # Rejection sampling within the pair does not count as an extra proposal.
        while True:
            si = np.random.randint(k)
            a = matrix[i, si]
            bit_a = one << np.uint64(a % 64)
            in_j_a = (lo[j] & bit_a) != 0 if a < 64 else (hi[j] & bit_a) != 0
            if not in_j_a:
                break
        while True:
            sj = np.random.randint(k)
            b = matrix[j, sj]
            bit_b = one << np.uint64(b % 64)
            in_i_b = (lo[i] & bit_b) != 0 if b < 64 else (hi[i] & bit_b) != 0
            if not in_i_b:
                break
        ni_lo = lo[i]
        ni_hi = hi[i]
        nj_lo = lo[j]
        nj_hi = hi[j]
        if a < 64:
            ni_lo ^= bit_a
            nj_lo ^= bit_a
        else:
            ni_hi ^= bit_a
            nj_hi ^= bit_a
        if b < 64:
            ni_lo ^= bit_b
            nj_lo ^= bit_b
        else:
            ni_hi ^= bit_b
            nj_hi ^= bit_b
        key_i = (ni_lo, ni_hi)
        key_j = (nj_lo, nj_hi)
        if key_i in seen or key_j in seen:
            continue
        old_i = (lo[i], hi[i])
        old_j = (lo[j], hi[j])
        del seen[old_i]
        del seen[old_j]
        seen[key_i] = i
        seen[key_j] = j
        lo[i], hi[i] = ni_lo, ni_hi
        lo[j], hi[j] = nj_lo, nj_hi
        matrix[i, si] = b
        matrix[j, sj] = a
        accepted += 1
    return accepted


def prepare(records):
    elements = sorted(set().union(*map(set, records)))
    if len(elements) > 128:
        raise ValueError("At most 128 distinct elements supported by this 2×64-bit implementation")
    position = {e:i for i,e in enumerate(elements)}
    result = {}
    for k, layer in sorted(by_order(records).items()):
        items = sorted(layer)
        matrix = np.array([[position[e] for e in x] for x in items], dtype=np.int64)
        low = np.zeros(len(items), dtype=np.uint64)
        high = np.zeros(len(items), dtype=np.uint64)
        seen = Dict.empty(key_type=types.UniTuple(types.uint64, 2), value_type=types.int64)
        for row, item in enumerate(items):
            a = b = 0
            for e in item:
                ix = position[e]
                if ix < 64:
                    a |= 1 << ix
                else:
                    b |= 1 << (ix - 64)
            low[row], high[row] = a, b
            seen[(low[row], high[row])] = row
        result[k] = [matrix,low,high,seen]
    return elements, result


def decode(elements, states):
    records = set()
    for k,(matrix, lo, hi, seen) in states.items():
        for a,b in zip(lo,hi):
            indexes = []
            value = int(a) | (int(b) << 64)
            while value:
                bit = value & -value
                indexes.append(bit.bit_length() - 1)
                value ^= bit
            if len(indexes) != k:
                raise AssertionError("Record size changed during randomization")
            records.add(tuple(sorted(elements[p] for p in indexes)))
    return records


def frequency_signature(records):
    out = {}
    for record in records:
        for el in record:
            out[el,len(record)] = out.get((el,len(record)), 0) + 1
    return out


def run_scope(path, chains=8, draws=200, burnin=9.0, interval=1.0,
              base_seed=2026112101, max_order=9, output=None, verify=False):
    original = read_compositions(path)
    expected_signature = frequency_signature(original)
    results = []
    diagnostics = []
    for chain in range(1, chains + 1):
        seed = base_seed + 1000003 * chain
        elements, states = prepare(original)
        chain_rates = []
        accepted_total = 0
        for k,state in states.items():
            matrix,lo,hi,seen = state
            if len(matrix) < 2:
                continue
            proposals = round(burnin * k * len(matrix))
            accepted_total += mix_layer(matrix,lo,hi,seen,proposals,(seed + 1009*k) % (2**31-1))
        for draw in range(draws):
            for k,state in states.items():
                matrix,lo,hi,seen = state
                if len(matrix) < 2:
                    continue
                proposals = round(interval*k*len(matrix))
                accepted_total += mix_layer(matrix,lo,hi,seen,proposals,
                                            (seed + 1009*k + 104729*(draw+1)) % (2**31-1))
            sample = decode(elements, states)
            if len(sample) != len(original):
                raise AssertionError("Nonunique or missing records after swapping")
            if verify and frequency_signature(sample) != expected_signature:
                raise AssertionError("Element-by-order frequency invariants were violated")
            rows, pooled = summary(sample, 3, max_order)
            row = dict(chain=chain, draw=draw+1, complete_rate=pooled['complete_rate'],
                       dual_parent_rate=pooled['dual_rate'],
                       conditional_continuity=pooled['conditional_rate'])
            for t in rows:
                if t['complete_rate'] is not None:
                    row[f"F_{t['order']}"] = t['complete_rate']
            results.append(row)
            chain_rates.append(pooled['complete_rate'])
        diagnostics.append(dict(chain=chain, accepted_proposals=accepted_total,
                                mean_complete_rate=float(np.mean(chain_rates))))
        print(f"chain {chain}/{chains}: pooled mean = {100*np.mean(chain_rates):.3f}%",flush=True)
    means = {key: float(np.mean([r[key] for r in results if r.get(key) is not None]))
             for key in results[0] if key not in {'chain','draw'}}
    print(f"Mean full continuity: {means['complete_rate']*100:.4f}% over {len(results)} retained states")
    if output:
        dest = Path(output)
        dest.parent.mkdir(parents=True,exist_ok=True)
        with dest.open('w',encoding='utf-8',newline='') as fp:
            cols = list(dict.fromkeys(k for r in results for k in r))
            writer=csv.DictWriter(fp,fieldnames=cols)
            writer.writeheader();writer.writerows(results)
        dest.with_suffix('.summary.json').write_text(json.dumps({
            'source':str(path),'records':len(original),'chains':chains,'draws':draws,
            'burnin_membership':burnin,'interval_membership':interval,
            'seed_schedule':f'{base_seed} + 1000003 * chain',
            'random_generator':'Numba np.random.seed (NOT historical MT19937-64)',
            'means':means,'diagnostics':diagnostics
        },indent=2), encoding='utf-8')
    return results,means


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',default='data/compositions_103.txt')
    p.add_argument('--scope',choices=['103','78'],default='103')
    p.add_argument('--chains',type=int,default=8)
    p.add_argument('--draws',type=int,default=200)
    p.add_argument('--burnin',type=float,default=9.)
    p.add_argument('--interval',type=float,default=1.)
    p.add_argument('--max-order',type=int,default=9)
    p.add_argument('--output',default=None)
    p.add_argument('--verify',action='store_true',help='Check full frequency signature for every draw')
    args=p.parse_args()
    if args.scope=='78' and args.input=='data/compositions_103.txt':
        args.input='data/compositions_78.txt'
    if args.chains<1 or args.draws<1 or args.burnin<0 or args.interval<0:
        p.error('Invalid chain/draw settings')
    run_scope(args.input, chains=args.chains,draws=args.draws,burnin=args.burnin,
              interval=args.interval,base_seed=2026112101 if args.scope=='103' else 2026112102,
              max_order=args.max_order,
              output=args.output or f'results/frequency_null_{args.scope}.csv',verify=args.verify)

if __name__=='__main__':main()
