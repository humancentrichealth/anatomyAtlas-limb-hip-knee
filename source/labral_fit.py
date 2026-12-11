# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure exact chart-projected labral seat and prepare a rim-conforming fit."""
import json,math,sys
import author as a
import profiles as p
from occupancy_routes import NativeSurface
from fitting import constrained_rings,closest,labrum,mean
from topology import decode_geometry

def intercept(q,body):
    impact=[]
    for j in body.projection.get(tuple(math.floor(i/body.step) for i in q[1:]),()):
        low,high,o,e,f=body.boundary[j]
        if not low[1]<=q[1]<=high[1] or not low[2]<=q[2]<=high[2]:
            continue
        d=e[1]*f[2]-e[2]*f[1]
        if abs(d)<1e-15:
            continue
        y,z=q[1]-o[1],q[2]-o[2]
        u,v=(y*f[2]-z*f[1])/d,(z*e[1]-y*e[2])/d
        if u>=-1e-9 and v>=-1e-9 and u+v<=1+1e-9:
            impact.append(o[0]+u*e[0]+v*f[0])
    return impact

def seat(rings,body,side):
    sign=1 if side=='right' else -1
    def gap(point):
        hits=intercept(point,body)
        return min(sign*(x-point[0]) for x in hits) if hits else None
    estimates=[]
    for i,ring in enumerate(rings):
        near=(rings[max(0,i-1)],ring,rings[min(i+1,len(rings)-1)])
        probes=list(ring)
        for neighbor in (near[0],near[2]):
            probes.extend(p.mul(p.add(v,w),.5) for v,w in zip(ring,neighbor))
        values=[r for q in probes if (r:=gap(q)) is not None]
        estimates.append(max(0.,min(values,default=0.)-.00023))
    # Bound transfer by the near-face margin sampled on adjacent native loft strips.
    transfer=[min(estimates[max(0,i-1):i+2]) for i in range(len(rings))]
    moved=[[(x+sign*shift,y,z) for x,y,z in ring] for shift,ring in zip(transfer,rings)]
    return moved,estimates,transfer

def main():
    historic=json.loads((a.HERE/'attachment-fits-i.json').read_bytes())
    profiles=historic['profiles']
    limbs={}
    for side in p.SIDES:
        key=side+'-acetabular-labrum'
        geometry=a.HERE/'mounted-i/export/components'
        rim=NativeSurface(geometry/(side+'-acetabular-rim.10d'),'acetabular-rim')
        old=profiles[key][0]
        rings,estimates,transfer=seat(old,rim,side)
        profiles[key][0]=rings
        name=side+'-transverse-acetabular-ligament'
        ligament=profiles[name][0]
        for i,ring in enumerate(ligament):
            frac=i/(len(ligament)-1)
            shift=(1-frac)*transfer[0]+frac*transfer[-1]
            sign=1 if side=='right' else -1
            ligament[i]=[(x+sign*shift,y,z) for x,y,z in ring]
        limbs[side]={'nativeRim':rim.source,'previousLabrum':a.pin(geometry/(key+'.10d')),
            'nativeRimDirectedSurfaceClearancesMetres':estimates,'rotationFramePreservingShiftsMetres':transfer}
        print(side,[(j,round(v*1000,2),round(transfer[j]*1000,2)) for j,v in enumerate(estimates)],flush=True)
    a.save(a.HERE/'attachment-fits-j.json',{'profiles':profiles,'witnesses':historic['witnesses'],'labralFitting':limbs,'original':a.pin(a.HERE/'attachment-fits-i.json')})

if __name__=='__main__':main()
