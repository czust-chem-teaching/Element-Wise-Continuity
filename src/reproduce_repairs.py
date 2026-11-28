#!/usr/bin/env python3
"""Literature-guided augmentation and tier-sensitive restoration of ORIGINAL records.

Tier A: directly synthesized or experimentally characterized elemental set;
Tier B: characterized, variable/nonstoichiometric material;
Tier C: indirect product identification.
These tiers are evidence categories, NOT claims about synthetic feasibility.
"""
from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
from continuity_core import Analyzer,canonical,load_compositions,write_csv

TIERS=(('A','A'),('AB','A+B'),('ABC','A+B+C'))


def load_candidates(filepath):
    with Path(filepath).open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
    for r in rows:
        r['node']=canonical(r['composition'].split(','))
        if r['tier'] not in ('A','B','C'):
            raise ValueError(f"Unknown tier: {r['tier']}")
    if len({r['node'] for r in rows})!=len(rows):
        raise ValueError('Duplicated candidate sets')
    return rows


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--data',default='data/compositions_103.txt')
    p.add_argument('--excluded',default='data/excluded_25.txt')
    p.add_argument('--candidates',default='validation/literature_candidates.csv')
    p.add_argument('--out',default='results/repair_recomputed')
    p.add_argument('--assert-paper',action='store_true')
    args=p.parse_args()
    all_data=load_compositions(args.data)
    excluded=set(Path(args.excluded).read_text(encoding='utf-8').split())
    scopes={'103':all_data,'78':{x for x in all_data if set(x).isdisjoint(excluded)}}
    candidates=load_candidates(args.candidates)
    out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    summary=[];repairs=[];absent=[]
    for scope,db in scopes.items():
        base=Analyzer(db)
        original_nodes=sorted((x for x in db if 3<=len(x)<=7),key=lambda x:(len(x),x))
        broken_orig={x for x in original_nodes if base.traceable(x)!=set(x)}
        newnodes={r['node'] for r in candidates if (scope=='103' or set(r['node']).isdisjoint(excluded))}
        augmented={}
        for code,_ in TIERS:
            allowed={r['node'] for r in candidates if r['tier'] in code and r['node'] in newnodes}
            augmented[code]=Analyzer(db|allowed)
        for k in range(3,8):
            broken_k=[x for x in broken_orig if len(x)==k]
            bdual=sum(len(base.parents(x))>=2 for x in broken_k)
            for code,label in TIERS:
                done=[x for x in broken_k if augmented[code].traceable(x)==set(x)]
                summary.append({'scope':scope,'k':k,'evidence_scope':label,
                                'original_n':sum(len(x)==k for x in original_nodes),
                                'original_broken':len(broken_k),
                                'original_broken_dual':bdual,
                                'repaired_original':len(done),
                                'repaired_original_dual':sum(len(base.parents(x))>=2 for x in done),
                                'broken_original_remaining':len(broken_k)-len(done)})
        for x in sorted(broken_orig,key=lambda x:(len(x),x)):
            trace=base.traceable(x)
            statuses={code:int(augmented[code].traceable(x)==set(x)) for code,_ in TIERS}
            if statuses['ABC']:
                # Candidate attribution is a dependency check: separately remove each candidate
                # from all-added scenario and see whether the target becomes incomplete.
                necessary=[]
                for r in candidates:
                    if r['node'] in newnodes:
                        rest=Analyzer(db|(newnodes-{r['node']}))
                        if rest.traceable(x)!=set(x):necessary.append(','.join(r['node']))
                repairs.append({'scope':scope,'k':len(x),'original_composition':','.join(x),
                                'parents_before':len(base.parents(x)),
                                'missing_before':','.join(e for e in x if e not in trace),
                                'restored_A':statuses['A'],'restored_AB':statuses['AB'],
                                'restored_ABC':statuses['ABC'],
                                'necessary_additions':';'.join(necessary)})
        absent.extend({'scope':scope,'composition':','.join(r['node']),
                       'tier':r['tier'],'originally_present':int(r['node'] in db)} for r in candidates if r['node'] in newnodes)
    write_csv(out/'restoration_by_tier_and_order.csv',summary)
    write_csv(out/'restored_original_compositions.csv',repairs)
    write_csv(out/'candidate_presence.csv',absent)
    checks={scope:{code:sum(r['scope']==scope and r['restored_'+code] for r in repairs) for code,_ in TIERS} for scope in scopes}
    (out/'restoration_summary.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf-8')
    if args.assert_paper:
        expected={scope:{'A':19,'AB':32,'ABC':36} for scope in scopes}
        if checks!=expected:
            raise SystemExit('Restoration result mismatch! '+json.dumps(checks))
    print(json.dumps(checks,indent=2))

if __name__=='__main__':main()
