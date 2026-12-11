# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure the gap between separately prepared femoral stem and articular segments."""
from math import dist
import author as a
from fitting import closest
from topology import decode_geometry

folder=a.HERE/'mounted-k/export/components'
receipt={}
for side in ('right','left'):
    shaft=decode_geometry(folder/(side+'-femoral-shaft.10d'))[0]
    output={}
    for part in ('proximal-femur','lateral-femoral-condyle','medial-femoral-condyle'):
        surface=decode_geometry(folder/(side+'-'+part+'.10d'))
        bounds=(min(v[1] for v in surface[0])-.035,max(v[1] for v in surface[0])+.035)
        focus=[q for q in shaft if bounds[0]<=q[1]<=bounds[1]]
        d,x,y=min((dist(x,y),x,y) for x in focus for y in [closest(x,surface)])
        output[part]={'vertexToTriangleSeparationMm':d*1000,'preparedShaftPoint':x,'preparedArticularPoint':y,
            'nativeArticularSource':a.pin(folder/(side+'-'+part+'.10d'))}
    receipt[side]={'nativeShaftReference':a.pin(folder/(side+'-femoral-shaft.10d')),'measuredEnds':output}
    print(side,output)
a.save(a.HERE/'diaphyseal-preparation-fit-k.json',{'registeredShaftClearances':receipt,
       'primary':a.pin(a.HERE/'whole-full-k/export'/(a.SLUG+'.10d')),
       'scope':'Finite preparation joins near the two distinct joint complexes. Distances are sampled from exact encoded diaphyseal vertices to nearest native articular triangles.'})
