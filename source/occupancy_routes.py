# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Qualify actual 3-D joint paths against decoded tissue surfaces."""
from collections import defaultdict,deque
from functools import lru_cache
from itertools import product
from math import floor
from pathlib import Path
import sys
import author as a
import profiles as p
from route_review import ANCHORS
from signed_graph import lattice,STEPS
from topology import decode_geometry

class NativeSurface:
    def __init__(self,source, label):
        vertices,faces=decode_geometry(source)
        self.label=label
        self.source=a.pin(source)
        self.step=.004
        self.boundary=[]
        self.bins=defaultdict(list)
        self.projection=defaultdict(list)
        self.minimum=tuple(min(v[i] for v in vertices) for i in range(3))
        self.maximum=tuple(max(v[i] for v in vertices) for i in range(3))
        for i,face in enumerate(faces):
            t=tuple(vertices[k] for k in face)
            low=tuple(min(v[j] for v in t) for j in range(3))
            high=tuple(max(v[j] for v in t) for j in range(3))
            ar=self.buckets(low,high)
            self.boundary.append((low,high,t[0],p.sub(t[1],t[0]),p.sub(t[2],t[0])))
            for bin in product(*ar):
                self.bins[bin].append(i)
            for bin in product(*ar[1:]):
                self.projection[bin].append(i)

    def buckets(self,low,high):
        return tuple(range(floor(x/self.step),floor(y/self.step)+1) for x,y in zip(low,high))

    def intersects(self,x,y):
        low=tuple(min(i,j) for i,j in zip(x,y))
        high=tuple(max(i,j) for i,j in zip(x,y))
        if any(l>h or r>b for l,h,r,b in zip(low,self.maximum,self.minimum,high)):
            return False
        direction=p.sub(y,x)
        candidates=set(index for bin in product(*self.buckets(low,high)) for index in self.bins.get(bin,()))
        for index in candidates:
            t_low,t_high,o,e,f=self.boundary[index]
            if any(l>h or r>b for l,h,r,b in zip(low,t_high,t_low,high)):
                continue
            ray=p.cross(direction,f)
            d=p.dot(ray,e)
            if abs(d)<1e-15:
                continue
            h=p.sub(x,o)
            b1=p.dot(h,ray)/d
            n=p.cross(h,e)
            b2=p.dot(direction,n)/d
            distance=p.dot(f,n)/d
            if b1>=-1e-7 and b2>=-1e-7 and b1+b2<=1+1e-7 and -1e-7<=distance<=1+1e-7:
                return True
        return False

    def occupies(self,q):
        if not all(l<=i<=r for l,i,r in zip(self.minimum,q,self.maximum)):
            return False
        impact=[]
        for j in self.projection.get(tuple(floor(i/self.step) for i in q[1:]),()):
            low,high,o,e,f=self.boundary[j]
            if not low[1]<=q[1]<=high[1] or not low[2]<=q[2]<=high[2]:
                continue
            d=e[1]*f[2]-e[2]*f[1]
            if abs(d)<1e-15:
                continue
            y,z=q[1]-o[1],q[2]-o[2]
            u,v=(y*f[2]-z*f[1])/d,(z*e[1]-y*e[2])/d
            offset=o[0]+u*e[0]+v*f[0]-q[0]
            if u>=-1e-9 and v>=-1e-9 and u+v<=1+1e-9 and offset>=0:
                impact.append(offset)
        if not impact:
            return False
        impact.sort()
        return (1+sum(y-x>1e-8 for x,y in zip(impact,impact[1:])))%2==1

def review(role,source,mounted):
    side,region=role.split('-')
    allparts=p.HIP if region=='hip' else p.KNEE
    names=sorted(allparts.intersection(p.parts())|{'femoral-shaft'})
    constituents=[NativeSurface(mounted/(side+'-'+name+'.10d'),name) for name in names]
    wall=NativeSurface(source/'joint.10d','local-capsule-wall')
    field=source/'joint.sdfb'
    shape,phi,coord,near=lattice(field)

    @lru_cache(maxsize=None)
    def occupied(q):
        point=coord(q)
        return any(body.occupies(point) for body in constituents)

    @lru_cache(maxsize=None)
    def legal(start,end):
        v,w=coord(start),coord(end)
        return not any(body.intersects(v,w) for body in constituents+[wall])

    hints=[near(p.orient(target,side,region)) for target in ANCHORS[region]]
    def close(target):
        candidates=[tuple(i+j for i,j in zip(target,delta)) for delta in product(range(-2,3),repeat=3)]
        use=[c for c in candidates if all(0<=i<n for i,n in zip(c,shape)) and phi(c)>0 and not occupied(c)]
        return max(use,key=phi)
    stations=[close(t) for t in hints]
    if len(set(stations))<2:
        k=stations[0]
        for h in ((4,0,0),(-4,0,0),(0,0,4),(0,0,-4)):
            choice=close(tuple(i+j for i,j in zip(k,h)))
            if choice!=k:
                stations[1]=choice
                break
    queue=deque([stations[0]])
    visited={stations[0]:None}
    rejected_occupancy=0
    rejected_edges=0
    boundary=False
    while queue:
        start=queue.popleft()
        boundary|=any(i in (0,n-1) for i,n in zip(start,shape))
        for delta in STEPS:
            end=tuple(i+j for i,j in zip(start,delta))
            if end in visited or not all(0<=i<n for i,n in zip(end,shape)) or phi(end)<=0:
                continue
            if occupied(end):
                rejected_occupancy+=1
                continue
            if not legal(*sorted((start,end))):
                rejected_edges+=1
                continue
            visited[end]=start
            queue.append(end)
    paths=[]
    for anchor in stations[1:]:
        path=[]
        if anchor in visited:
            while anchor is not None:
                path.append({'pointMetres':coord(anchor),'capsularSignedDistanceMetres':phi(anchor)})
                anchor=visited[anchor]
        paths.append(path[::-1])
    print(role,len(visited),len(stations),[len(q) for q in paths],boundary,flush=True)
    assert not boundary and len(visited)>=10 and any(len(path)>1 for path in paths)
    return {'wall':wall.source,'field':a.pin(field),'nativeSolidMasks':{x.label:x.source for x in constituents},
            'sampledGrid':shape,'neighborCount':14,'freeReachableNodes':len(visited),'boundaryReached':boundary,
            'occupancyVetoes':rejected_occupancy,'surfaceCrossingVetoes':rejected_edges,
            'paths':paths,'anchorExits':[{'pointMetres':coord(q),'connected':q in visited} for q in stations]}

if __name__=='__main__':
    mounted=a.HERE/sys.argv[1]/'export/components'
    names=[side+'-'+region for side in p.SIDES for region in p.REGIONS]
    result={role:review(role,a.HERE/(role+'-a')/'export',mounted) for role in names}
    a.save(a.HERE/sys.argv[2],{'anatomicalJointGaps':result,
      'scope':'Exact occupancy-based 14-direction paths within each sealed positive capsule region. Native wall and tissue triangles veto edges that cross a solid even if both endpoints are positive.'})
