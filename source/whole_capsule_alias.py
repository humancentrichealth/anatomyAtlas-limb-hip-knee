# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Read sparse field witnesses and explicit placement for the four physical capsule constituents."""
from collections import deque
from itertools import product
from pathlib import Path
import sys
import author as a
import profiles as p
from signed_graph import lattice, STEPS
from route_review import ANCHORS
from occupancy_routes import NativeSurface
from labral_fit import intercept

def run(whole,report):
    root=a.HERE/whole/'export'
    leaf=root/(a.SLUG+'.10d')
    field=leaf.with_suffix('.sdfb')
    caps=root/'views/intact_capsular.10d'
    size,phi,geom,near=lattice(field)
    observations={}
    for side in p.SIDES:
        role=side+'-hip'
        solid=NativeSurface(root/'components'/(role+'-capsule.10d'),role+'-capsule')
        base=near(p.orient(ANCHORS['hip'][0],side,'hip'))
        options=[]
        for delta in product(range(-3,4),repeat=3):
            sample=tuple(x+y for x,y in zip(base,delta))
            if not all(0<=x<n for x,n in zip(sample,size)) or phi(sample)<=0:
                continue
            point=geom(sample)
            crosses=sorted(set(round(x,8) for x in intercept(point,solid)))
            back=sum(x<point[0] for x in crosses)
            front=sum(x>point[0] for x in crosses)
            if back==front==2:
                options.append((phi(sample),sample))
        _,q=max(options)
        visited={q:None};queue=deque([q]);endpoint=None
        while queue and endpoint is None:
            cur=queue.popleft()
            if 0 in cur or any(x==n-1 for x,n in zip(cur,size)):
                endpoint=cur
                break
            for t in STEPS:
                nxt=tuple(x+y for x,y in zip(cur,t))
                if nxt not in visited and all(0<=x<n for x,n in zip(nxt,size)) and phi(nxt)>0:
                    queue.append(nxt)
                    visited[nxt]=cur
        route=[]
        while endpoint:
            route.append(endpoint);endpoint=visited[endpoint]
        route.reverse()
        veto=[{'a':geom(x),'b':geom(y),'signsM':[phi(x),phi(y)]}
                   for x,y in zip(route,route[1:]) if solid.intersects(geom(x),geom(y))]
        assert veto
        observations[role]={'coarseRawExteriorLeak':True,'exactNativeWallVetoes':veto,'nativeGrid':size,'nativeWall':solid.source,
                           'rawEscapePath':[{ 'pointM':geom(x),'phiM':phi(x) } for x in route]}
    a.save(a.HERE/report,{'nativeCapsuleSampler':a.pin(caps),'nativeSealedLeaf':a.pin(leaf),'nativeField':a.pin(field),
              'observations':observations,'scope':'Coarse grid alias controls. These positive raw digital escape paths cross the actual enclosing native wall, so only the registered local physical routes are certified.'})

if __name__=='__main__':
    run(*sys.argv[1:])
