#!/usr/bin/env python3
"""Exact Python/Numba port of archived continuous_null.cpp for elemental-set null models.

The archived chemical metadata CSV and original C++'s rejection sampler,
MT19937-64 implementation (including 64-bit modulus), per-chain seeds,
selection of exchange pools, and metric definitions are preserved.

Requires NumPy and Numba. Run from any directory; defaults point to repository files.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from numba import njit, types
from numba.typed import Dict

ROOT=Path(__file__).resolve().parent.parent
MASK=types.UniTuple(types.uint64,2)
F=np.uint64(6364136223846793005)
A=np.uint64(0xB5026F5AA96619E9)
UP=np.uint64(0xFFFFFFFF80000000)
LOW=np.uint64(0x7FFFFFFF)
B=np.uint64(0x71D67FFFEDA60000)
C=np.uint64(0xFFF7EEE000000000)
D=np.uint64(0x5555555555555555)

@njit(cache=True)
def mt_seed(seed):
    state=np.zeros(312,dtype=np.uint64)
    state[0]=np.uint64(seed)
    for i in range(1,312):
        v=state[i-1]
        state[i]=F*(v^(v>>np.uint64(62)))+np.uint64(i)
    return state

@njit(cache=True)
def mt_next(s,pos):
    if pos>=312:
        for i in range(312):
            v=(s[i]&UP)|(s[(i+1)%312]&LOW)
            w=v>>np.uint64(1)
            if v&np.uint64(1):w ^= A
            s[i]=s[(i+156)%312]^w
        pos=0
    x=s[pos]
    pos+=1
    x^=(x>>np.uint64(29))&D
    x^=(x<<np.uint64(17))&B
    x^=(x<<np.uint64(37))&C
    x^=x>>np.uint64(43)
    return x,pos

@njit(cache=True)
def popcount64(x):
    count=0
    while x:
        count+=1
        x=x&(x-np.uint64(1))
    return count

@njit(cache=True)
def make_used(low,high):
    used=Dict.empty(key_type=MASK,value_type=types.int32)
    for i in range(len(low)):
        m=(low[i],high[i])
        if m in used:raise ValueError('Duplicate input sets')
        used[m]=np.int32(1)
    return used

@njit(cache=True)
def attempts(state,lo,hi,bitlo,bithi,slots_row,slots_pos,pool_start,pool_size,pool_cdf,used,rng,rngpos,n):
    """The three random draws, pool CDF order and duplicate rejection match C++."""
    n_accept=0
    total=pool_cdf[len(pool_cdf)-1]
    for _ in range(n):
        z,rngpos=mt_next(rng,rngpos)
        z=int(z%np.uint64(total))
        pool_ix=int(np.searchsorted(pool_cdf,z,side='right'))
        start=pool_start[pool_ix]
        size=pool_size[pool_ix]
        v,rngpos=mt_next(rng,rngpos)
        ai=start+int(v%np.uint64(size))
        v,rngpos=mt_next(rng,rngpos)
        bi=start+int(v%np.uint64(size))
        a=slots_row[ai];b=slots_row[bi]
        if a==b:continue
        ap=slots_pos[ai];bp=slots_pos[bi]
        x=state[a,ap];y=state[b,bp]
        if x==y:continue
        xlo=bitlo[x];xhi=bithi[x]
        ylo=bitlo[y];yhi=bithi[y]
        alo=lo[a];ahi=hi[a];blo=lo[b];bhi=hi[b]
        if ((alo & ylo) != 0 or (ahi & yhi) != 0 or
            (blo & xlo) != 0 or (bhi & xhi) != 0):continue
        nal=alo^xlo^ylo; nah=ahi^xhi^yhi
        nbl=blo^xlo^ylo; nbh=bhi^xhi^yhi
        new_a=(nal,nah);new_b=(nbl,nbh)
        if new_a==new_b:continue
        old_a=(alo,ahi);old_b=(blo,bhi)
        if ((new_a!=old_a and new_a!=old_b and new_a in used) or
            (new_b!=old_a and new_b!=old_b and new_b in used)):continue
        del used[old_a]
        del used[old_b]
        used[new_a]=np.int32(1)
        used[new_b]=np.int32(1)
        lo[a]=nal;hi[a]=nah
        lo[b]=nbl;hi[b]=nbh
        state[a,ap]=y;state[b,bp]=x
        n_accept+=1
    return n_accept,rngpos

@njit(cache=True)
def measure(state,lo,hi,bitlo,bithi,sorted_rows,orders):
    """C++ Stat: each arity 3..10, counters and parent-count histograms."""
    reach=Dict.empty(key_type=MASK,value_type=MASK)
    # cols: tot, parents2, full, both, reachedpos, totalpos, parentSum,
    # failures; p0..p10 at [8:19], g0..g10 at [19:30]
    output=np.zeros((11,30),dtype=np.int64)
    for i in sorted_rows:
        k=orders[i]
        me=(lo[i],hi[i])
        if k==2:
            reach[me]=me
            continue
        rl=np.uint64(0);rh=np.uint64(0);parents=0
        for j in range(k):
            e=state[i,j]
            pk=(lo[i]^bitlo[e],hi[i]^bithi[e])
            if pk in reach:
                p=reach[pk]
                rl|=p[0];rh|=p[1]
                parents+=1
        reach[me]=(rl,rh)
        if k<3 or k>10:continue
        z=popcount64(rl)+popcount64(rh)
        isfull=rl==lo[i] and rh==hi[i]
        isdual=parents>=2
        output[k,0]+=1
        output[k,1]+=int(isdual)
        output[k,2]+=int(isfull)
        output[k,3]+=int(isdual and isfull)
        output[k,4]+=z
        output[k,5]+=k
        output[k,6]+=parents
        output[k,7]+=int(isdual and not isfull)
        output[k,8+parents]+=1
        if isfull:output[k,19+parents]+=1
    return output

@njit(cache=True)
def simulate_chain(state,lo,hi,bitlo,bithi,slots_row,slots_pos,pool_start,pool_size,pool_cdf,
                   sorted_rows,orders,seed,burn,nthin,nsamples):
    used=make_used(lo,hi)
    rng=mt_seed(seed)
    rngpos=312
    burn_acc,rngpos=attempts(state,lo,hi,bitlo,bithi,slots_row,slots_pos,pool_start,pool_size,pool_cdf,
                             used,rng,rngpos,burn)
    samples=np.zeros((nsamples,11,30),dtype=np.int64)
    acc=np.zeros(nsamples,dtype=np.int64)
    for draw in range(nsamples):
        nacc,rngpos=attempts(state,lo,hi,bitlo,bithi,slots_row,slots_pos,pool_start,pool_size,pool_cdf,
                             used,rng,rngpos,nthin)
        acc[draw]=nacc
        samples[draw,:,:]=measure(state,lo,hi,bitlo,bithi,sorted_rows,orders)
    return samples,acc,burn_acc,state,lo,hi


def load_rows(path):
    rows=[];seen=set()
    for ln,s in enumerate(path.read_text(encoding='utf-8-sig').splitlines(),1):
        if not s.strip():continue
        r=tuple(sorted(set(z.strip() for z in s.split(',') if z.strip())))
        if len(r)<2 or len(r)!=len([z for z in s.split(',') if z.strip()]):
            raise ValueError(f'{path}:{ln}: invalid elemental set')
        if r in seen:raise ValueError(f'Duplicate elemental set on line {ln}')
        rows.append(r);seen.add(r)
    names=sorted({e for r in rows for e in r})
    ids={e:i for i,e in enumerate(names)}
    idrows=[[ids[e] for e in r] for r in rows]
    return names,idrows


def read_metadata(path,names,field):
    # Original C++ assigns category IDs in CSV row order to FIRST occurrence of label.
    cids={};members={};typeidx=[]
    with path.open(newline='',encoding='utf-8-sig') as f:
        data=csv.DictReader(f)
        if field not in (data.fieldnames or []):raise ValueError(f'Metadata missing {field}')
        for row in data:
            el=row['element'].strip();group=row[field].strip()
            if el not in names:continue
            if group not in cids:cids[group]=len(cids)
            members[el]=cids[group]
    missing=set(names)-members.keys()
    if missing:raise ValueError(f'Elements absent in metadata: {sorted(missing)}')
    return [members[e] for e in names],members


def pack(rows,names,classes,mode):
    n=len(rows)
    maxlen=max(map(len,rows))
    state=np.full((n,maxlen),-1,dtype=np.int32)
    low=np.zeros(n,dtype=np.uint64)
    high=np.zeros(n,dtype=np.uint64)
    bitlo=np.zeros(len(names),dtype=np.uint64)
    bithi=np.zeros(len(names),dtype=np.uint64)
    for e in range(len(names)):
        if e<64:bitlo[e]=np.uint64(1)<<np.uint64(e)
        else:bithi[e]=np.uint64(1)<<np.uint64(e-64)
    groups={};incidences=0
    target=0
    if mode.startswith('target'):target=int(mode[6:])
    for i,row in enumerate(rows):
        k=len(row)
        state[i,:k]=row
        for e in row:
            low[i]|=bitlo[e];high[i]|=bithi[e]
            name=names[e]
            if ((mode=='finechem_fixed_binary' and k==2) or (target and k!=target) or
                (mode=='lockCH' and name in ('C','H')) or
                (mode=='lockCHON' and name in ('C','H','O','N')) or
                (mode=='lockCORE8' and name in ('C','H','O','N','P','S','Cl','F'))):continue
            inc=classes[e]
            groups.setdefault((k,inc),[]).append((i,row.index(e)))
            incidences+=1
    # map<pair<int,int>,vector<Pos>> in original C++ sorts these keys.
    row_slot=[];pos_slot=[];starts=[];sizes=[];cdf=[];tot=0
    for key,group in sorted(groups.items()):
        if len(group)<2:continue
        starts.append(tot);sizes.append(len(group));tot+=len(group);cdf.append(tot)
        for ri,p in group:
            row_slot.append(ri);pos_slot.append(p)
    if not cdf:raise ValueError('No exchange pools')
    args=(state,low,high,bitlo,bithi,
          np.array(row_slot,dtype=np.int32),np.array(pos_slot,dtype=np.int32),
          np.array(starts,dtype=np.int32),np.array(sizes,dtype=np.int32),np.array(cdf,dtype=np.int64))
    order=np.array([len(r) for r in rows],dtype=np.int32)
    ix=np.array(sorted(range(n),key=lambda i:len(rows[i])),dtype=np.int32)
    return args,ix,order,incidences,len(starts),tot


def verify_invariants(original,altered,masks_lo,masks_hi,names,classes):
    from collections import defaultdict
    if len(set(zip(map(int,masks_lo),map(int,masks_hi))))!=len(original):
        raise AssertionError('duplicate record after randomization')
    before=defaultdict(lambda:defaultdict(int));after=defaultdict(lambda:defaultdict(int))
    for i,(b,a) in enumerate(zip(original,altered)):
        k=len(b);na=list(map(int,a[:k]))
        for e in b:before[k][e]+=1
        for e in na:after[k][e]+=1
        if sorted(classes[e] for e in b)!=sorted(classes[e] for e in na):
            raise AssertionError(f'Chemical signature modified in row {i}')
        lo=hi=0
        for e in na:
            if e<64:lo|=1<<e
            else:hi|=1<<(e-64)
        if (lo,hi)!=(int(masks_lo[i]),int(masks_hi[i])):
            raise AssertionError(f'Invalid bitset in row {i}')
    if before!=after:raise AssertionError('Element-per-arity frequency changes')


def write_original_format(path,results,mode,chain,start_draw,accepts,thin):
    fieldnames=['mode','chain','draw','arity','n','parents2','allgrowth','both','reached_positions','total_positions',
                 'parent_sum','parent2_fail','accept','attempt']+[f'p{i}' for i in range(11)]+[f'g{i}' for i in range(11)]
    for d,table in enumerate(results):
        for k in range(3,11):
            vec=table[k]
            yield dict(zip(fieldnames,[mode,chain,d+start_draw,k]+list(map(int,vec[:8]))+
                                  [int(accepts[d]),thin]+list(map(int,vec[8:]))))


def historical_summary(samples,observed):
    totals=[];ds=[]
    for one in samples:
        tot=sum(int(one[k,0]) for k in range(3,8))
        complete=sum(int(one[k,2]) for k in range(3,8))
        dual=sum(int(one[k,1]) for k in range(3,8))
        totals.append(100*complete/tot)
        ds.append(100*dual/tot)
    return {'completeness_mean_percent':float(np.mean(totals)),
            'dual_parent_mean_percent':float(np.mean(ds)),
            'completeness_q025_percent':float(np.percentile(totals,2.5)),
            'completeness_q975_percent':float(np.percentile(totals,97.5)),
            'observed_percent':float(sum(observed[k,2] for k in range(3,8))/sum(observed[k,0] for k in range(3,8))*100),
            'draw_count':len(totals)}


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--scope',choices=['103','78'],default='103')
    p.add_argument('--mode',choices=['plain','fine','finechem','finechem_fixed_binary','lockCH','lockCHON','lockCORE8',
                                      'target4','target5','target6','target7'],default='finechem')
    p.add_argument('--input',type=Path)
    p.add_argument('--metadata',type=Path)
    p.add_argument('--chains',type=int,default=8)
    p.add_argument('--draws',type=int,default=200)
    p.add_argument('--burn',type=float,default=9.0)
    p.add_argument('--thin',type=float,default=1.0)
    p.add_argument('--seed',type=int)
    p.add_argument('--out',type=Path,default=ROOT/'results'/'randomization')
    p.add_argument('--audit',action='store_true',help='Audit category and frequency invariants for every chain')
    p.add_argument('--no-csv',action='store_true',help='Print summary only')
    args=p.parse_args(argv)
    if args.chains<1 or args.draws<1 or args.burn<0 or args.thin<0:p.error('invalid sampling options')
    filename='compositions_103.txt' if args.scope=='103' else 'compositions_78.txt'
    inp=args.input or ROOT/'data'/filename
    metafile=('metadata_103_rarelocked.csv' if args.scope=='103' else 'metadata_78_finechem.csv')
    meta=args.metadata or ROOT/'data'/metafile
    if args.seed is None:args.seed=2026112101 if args.scope=='103' else 2026112102
    field={'plain':'all','fine':'fine'}.get(args.mode,'finechem')
    names,rows=load_rows(inp)
    classes,cmap=read_metadata(meta,names,field) if field!='all' else ([0]*len(names),{})
    packed,indices,orders,incidences,pools,slots=pack(rows,names,classes,args.mode)
    obs=measure(*packed[:5],indices,orders)
    reference_n=14848 if args.scope=='103' else 14596
    if sum(obs[k,0] for k in range(3,8))!=reference_n:raise ValueError('Dataset does not match original paper')
    burn=int(np.floor(args.burn*incidences+0.5))
    thin=int(np.floor(args.thin*incidences+0.5))
    # Original uses seed+1000003*(ci+1), NOT standard Python random.Random.
    outputs=[];summaries=[]
    if not args.no_csv:args.out.mkdir(parents=True,exist_ok=True)
    f=None
    try:
        if not args.no_csv:
            f=(args.out/f'{args.scope}_{args.mode}_draws.csv').open('w',encoding='utf-8',newline='')
            fields=['mode','chain','draw','arity','n','parents2','allgrowth','both','reached_positions','total_positions',
                    'parent_sum','parent2_fail','accept','attempt']+[f'p{i}' for i in range(11)]+[f'g{i}' for i in range(11)]
            writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader()
        for ci in range(args.chains):
            initial=tuple(v.copy() for v in packed)
            seed=args.seed+1000003*(ci+1)
            samples,acc,burnacc,state,lo,hi=simulate_chain(*initial,indices,orders,seed,burn,thin,args.draws)
            if args.audit:verify_invariants(rows,state,lo,hi,names,classes)
            if f:
                writer.writerows(write_original_format(None,samples,args.mode,ci+1,1,acc,thin))
            outputs.extend(samples)
            print(f'chain {ci+1}/{args.chains}: burn {burnacc}/{burn}, '
                  f'accepted avg {float(np.mean(acc))/max(1,thin):.3%}',file=sys.stderr,flush=True)
    finally:
        if f:f.close()
    full=np.stack(outputs)
    result=historical_summary(full,obs)
    result.update({'scope':args.scope,'mode':args.mode,'chains':args.chains,'draws_per_chain':args.draws,
                   'burn_proposals':burn,'thin_proposals':thin,'incidences':incidences,'pool_count':pools,
                   'sampled_pool_positions':slots,'seed':args.seed,
                   'metadata_file':str(meta),'metadata_sha256':hashlib.sha256(meta.read_bytes()).hexdigest(),
                   'input_sha256':hashlib.sha256(inp.read_bytes()).hexdigest(),
                   'rng':'exact C++ mt19937_64, modulo n, seed+1000003*(chain+1)'})
    if not args.no_csv:
        (args.out/f'{args.scope}_{args.mode}_summary.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(result,indent=2,ensure_ascii=False))
    return 0

if __name__=='__main__':raise SystemExit(main())
