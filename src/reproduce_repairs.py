#!/usr/bin/env python3
"""Literature-tier A / A+B / A+B+C continuity restoration on original 3--7 targets.

Adds listed ELEMENT SETS to the graph; it does not certify chemical evidence.
"""
import argparse
import csv
from continuity_core import read_compositions, canonical, apply_additions

PAPER_RESTORED={'A':19,'AB':32,'ABC':36}

def candidates(path):
    by_tier={'A':set(),'B':set(),'C':set()}
    with open(path,encoding='utf-8-sig',newline='') as fh:
        for line in csv.DictReader(fh):
            level=line['tier'].strip().upper()
            if level not in by_tier:
                raise ValueError(f'Unexpected tier {level}')
            x=canonical(s.strip() for s in line['elements'].replace(';',',').split(','))
            by_tier[level].add(x)
    return by_tier

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',default='data/compositions_103.txt')
    p.add_argument('--candidates',default='validation/literature_candidates.csv')
    p.add_argument('--assert-paper',action='store_true')
    a=p.parse_args()
    data=read_compositions(a.input)
    c=candidates(a.candidates)
    union=set()
    for grade,tiers in [('A','A'),('AB','B'),('ABC','C')]:
        union |= c[tiers]
        result=apply_additions(data,union)
        print(f'{grade}: {len(union)} candidates; {result["restored"]} restored ' 
              f'(of {result["before_incomplete"]} original interruptions); '
              f'{result["restored_unchanged_parent"]} unchanged target-parent counts')
        if a.assert_paper and result['restored']!=PAPER_RESTORED[grade]:
            raise SystemExit(f'FAIL: expected {PAPER_RESTORED[grade]}, got {result["restored"]}')
    if a.assert_paper:
        print('PASS: original literature-restoration counts match paper.')

if __name__=='__main__':main()
