# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Coordinate-welded native joint topology and crossing-cohort receipts."""
from pathlib import Path
from collections import Counter
import sys
import author as a
import profiles as p
from topology import decode_geometry,inspect_leaf
from crossings import surface_pair_screen

def run(data,parts=None):
    v,t=decode_geometry(data)
    welded={}
    ix=[welded.setdefault(q,len(welded)) for q in v]
    result=surface_pair_screen(list(welded),[tuple(ix[j] for j in f) for f in t],report_limit=40000 if parts else 30)
    tags=[]
    if parts:
        from build_native import BONE
        order=[]
        parent=data.parent.parent/'components'
        names=[(side+'-femoral-shaft') for side in p.SIDES]
        for i,side in enumerate(p.SIDES):
            order.extend([names[i],*(side+'-'+k for k in p.parts())])
        order=[*[k for k in order if any(k.endswith('-'+name) for name in BONE)],
               *[k for k in order if not any(k.endswith('-'+name) for name in BONE)]]
        for k in order:tags.extend([k]*inspect_leaf(parent/(k+'.10d'))['meshTriangles'])
        assert len(tags)==len(t)
    cohorts=Counter()
    for event in result['firstCrossings']:
        ids=event['triangles']
        if tags:
            pair=tuple(sorted(tags[i] for i in ids))
            event['constituents']=pair
            cohorts[pair]+=1
    result['firstCrossings']=result['firstCrossings'][:20]
    return {'nativeSource':a.pin(data),'topology':inspect_leaf(data),'screen':result,
         'cohorts':[{'parts':k,'properCrossings':v} for k,v in cohorts.most_common()]}

if __name__=='__main__':
    file=Path(sys.argv[1]).resolve()
    result=run(file,len(sys.argv)>3)
    print(result['screen']['triangleCount'],result['screen']['crossingPairs'],result['screen']['testedPairs'],result['cohorts'][:12],flush=True)
    a.save(a.HERE/sys.argv[2],result)
