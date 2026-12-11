# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure the decoded labral contour projected onto its actual native osseous rim."""
from statistics import median
from pathlib import Path
import json, sys
import author as a
import profiles as p
from occupancy_routes import NativeSurface
from labral_fit import intercept
from topology import decode_geometry

if __name__=='__main__':
    folder=a.HERE/sys.argv[1]/'export/components'
    result={}
    for side in p.SIDES:
        source=folder/(side+'-acetabular-labrum.10d')
        vertices,triangles=decode_geometry(source)
        rim=NativeSurface(folder/(side+'-acetabular-rim.10d'),'acetabular-rim')
        sign=1 if side=='right' else -1
        observed=[]
        for sample in set(vertices):
            hits=intercept(sample,rim)
            if hits:
                observed.append((min(sign*(x-sample[0]) for x in hits),sample,hits))
        observed.sort()
        result[side]={'nativeLabrum':a.pin(source),'nativeRim':rim.source,'sampleCount':len(observed),
            'minimumProjectedClearanceMetres':observed[0][0],
            'lowerDecileProjectedClearanceMetres':observed[len(observed)//10][0],
            'medianProjectedClearanceMetres':median(v[0] for v in observed),
            'samplesWithinHalfMillimetre':sum(gap<=.0005 for gap,_,_ in observed),
            'measuredClosestNativeLabralPointM':observed[0][1],
            'correspondingRimIntersectionsXMetres':observed[0][2]}
        print(side,result[side]['minimumProjectedClearanceMetres'],result[side]['samplesWithinHalfMillimetre'],flush=True)
    a.save(a.HERE/sys.argv[2],{'labralRimClearances':result,'scope':'Clearances are along anatomical chart X to the first osseous face at actual native labral vertices. This certifies finite apposition and separation; attachment footprint is synthetic.'})
