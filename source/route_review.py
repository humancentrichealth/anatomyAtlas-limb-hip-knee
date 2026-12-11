# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Compare independently decoded, anatomically registered capsule-space components."""
from collections import deque
from pathlib import Path
import json
import sys
import author as a
import profiles as p
from signed_graph import lattice, STEPS

ANCHORS={
    'hip':[(.025,.0615,.0228),(.023,.0605,.0229),(.021,.061,.028)],
    'knee':[(-.0007,-.0495,-.0003),(.0211,-.0495,-.0235),(-.025,-.0495,-.0235)],
}


def review(path, roles):
    size, distance, coords, nearest=lattice(path)
    located={role:[nearest(p.orient(anchor,*role.split('-'))) for anchor in ANCHORS[role.split('-')[1]]] for role in roles}
    labels={}
    records={}
    for role,seeds in located.items():
        choice=next(q for q in seeds if distance(q)>0)
        q=deque([choice]); visited={choice}; boundary=None
        while q:
            x=q.popleft()
            if boundary is None and any(j in (0,n-1) for j,n in zip(x,size)):
                boundary=x
            for delta in STEPS:
                nxt=tuple(i+j for i,j in zip(x,delta))
                if nxt not in visited and all(0<=i<n for i,n in zip(nxt,size)) and distance(nxt)>0:
                    visited.add(nxt)
                    q.append(nxt)
        overlap={other:len(earlier.intersection(visited)) for other,earlier in labels.items()}
        labels[role]=visited
        records[role]={'grid':size,'positiveVisitedNodes':len(visited),'boundaryReached':boundary is not None,
                       'boundaryMetres':coords(boundary) if boundary else None,'pairwiseOverlap':overlap,
                       'anchors':[{'pointMetres':coords(x),'signedMetres':distance(x),'connected':x in visited} for x in seeds]}
    return {'nativeField':a.pin(path),'fields':records}


if __name__=='__main__':
    roles=[side+'-'+region for side in p.SIDES for region in p.REGIONS]
    local={role:review(a.HERE/(role+'-a')/'export/joint.sdfb',[role]) for role in roles}
    whole=a.HERE/(sys.argv[1] if len(sys.argv)>1 else 'whole-a')/'export'/(a.SLUG+'.sdfb')
    report=a.HERE/(sys.argv[2] if len(sys.argv)>2 else 'capsule-field-route-a.json')
    a.save(report,{'whole':review(whole,roles),'localized':local})
