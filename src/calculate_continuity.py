#!/usr/bin/env python3
"""Observed continuity and parent-coverage tables for both nested scopes."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
from continuity_core import Analyzer, load_compositions, summarize, write_csv


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--data',default='data/compositions_103.txt')
    p.add_argument('--excluded',default='data/excluded_25.txt')
    p.add_argument('--out',default='results/recomputed')
    p.add_argument('--assert-paper',action='store_true')
    args=p.parse_args()
    all_data=load_compositions(args.data)
    excluded=set(Path(args.excluded).read_text(encoding='utf-8').split())
    scopes={'103':all_data,'78':{x for x in all_data if set(x).isdisjoint(excluded)}}
    out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    allsummary=[];checks={}
    for scope,data in scopes.items():
        calc=Analyzer(data)
        rows=calc.rows()
        summary=summarize(rows,scope)
        allsummary+=summary
        broken=[r for r in rows if not r['fully_traceable']]
        dualbroken=[r for r in broken if r['dual_parent']]
        write_csv(out/f'broken_{scope}.csv',broken)
        write_csv(out/f'dual_parent_broken_{scope}.csv',dualbroken)
        checks[scope]={"all_compositions":len(data),"target_records":len(rows),
                       "complete":sum(x['fully_traceable'] for x in rows),
                       "broken":len(broken),"dual_parent_broken":len(dualbroken)}
    write_csv(out/'continuity_by_order.csv',allsummary)
    (out/'continuity_summary.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf-8')
    if args.assert_paper:
        expected={'103':{'all_compositions':17649,'target_records':14848,'complete':14294,'broken':554,'dual_parent_broken':75},
                  '78':{'all_compositions':17242,'target_records':14596,'complete':14129,'broken':467,'dual_parent_broken':35}}
        if checks!=expected:
            raise SystemExit('Manuscript reference values NOT reproduced:\n'+json.dumps(checks,indent=2))
    print(json.dumps(checks,indent=2))

if __name__=='__main__':main()
