#!/usr/bin/env python3
"""Observed elemental continuity from already-uploaded elemental-set files."""
import argparse
import json
from pathlib import Path
from continuity_core import read_compositions, summary

PAPER = {
 '103': {'all':17649,'pool_n':15638,'complete':14975,'k3_7_n':14848,'k3_7_complete':14294},
 '78': {'all':17242,'pool_n':15385,'complete':14809,'k3_7_n':14596,'k3_7_complete':14129},
}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scope',choices=('103','78'),default='103')
    p.add_argument('--input')
    p.add_argument('--assert-paper',action='store_true',help='Check recorded manuscript counts')
    p.add_argument('--output',help='Optional JSON result, in local ignored results/ directory')
    a=p.parse_args()
    path=a.input or f'data/compositions_{a.scope}.txt'
    records=read_compositions(path)
    rows, pooled=summary(records,3,9)
    _, early=summary(records,3,7)
    print(f'{path}: {len(records)} unique 2--10-element sets')
    print(' k     total   complete    percent     incomplete    >=2 parents')
    for row in rows:
        print(f"{row['order']:2d} {row['count']:9d} {row['complete']:10d} "
              f"{(100*row['complete_rate']):9.2f}% {row['broken']:12d} {row['dual_parent']:12d}")
    print(f"3--9: {pooled['complete']}/{pooled['count']} ({100*pooled['complete_rate']:.4f}%)")
    print(f"3--7: {early['complete']}/{early['count']} ({100*early['complete_rate']:.4f}%)")
    if a.assert_paper:
        expect=PAPER[a.scope]
        actual=dict(all=len(records),pool_n=pooled['count'],complete=pooled['complete'],
                    k3_7_n=early['count'],k3_7_complete=early['complete'])
        if actual!=expect:
            raise SystemExit(f'Paper count assertion failed! Actual={actual}, expected={expect}')
        print('PASS: all paper observed counts match.')
    if a.output:
        dest=Path(a.output)
        dest.parent.mkdir(parents=True,exist_ok=True)
        dest.write_text(json.dumps({'scope':a.scope,'rows':rows,'pool_3_9':pooled,'pool_3_7':early},
                                   ensure_ascii=False,indent=2),encoding='utf-8')

if __name__=='__main__':main()
