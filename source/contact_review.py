# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure registered insertion witnesses against the actual native host surfaces."""
import ast
import json
from types import SimpleNamespace
from math import dist
from pathlib import Path
import sys
import author as a
import profiles as p
from topology import decode_geometry

reference=Path('C:/github/synth/production/anatomy-wave77/musc-lower-complete-foot-r3/attachments.py')
tree=ast.parse(reference.read_text(encoding='utf-8-sig'))
for node in tree.body:
    if isinstance(node,ast.FunctionDef) and node.name=='closest_point':
        g={'p':SimpleNamespace(subtract=p.sub, add=p.add, mul=p.mul, dot=p.dot)}
        exec(compile(ast.Module(body=[node],type_ignores=[]),str(reference),'exec'),g)
        closest_point=g['closest_point']

CONTACTS={
 'ligamentum-teres':('acetabular-rim','proximal-femur'),
 'iliofemoral-superior':('acetabular-rim','proximal-femur'),
 'iliofemoral-inferior':('acetabular-rim','proximal-femur'),
 'pubofemoral':('acetabular-rim','proximal-femur'),
 'ischiofemoral':('acetabular-rim','proximal-femur'),
 'anterior-cruciate-ligament':('lateral-femoral-condyle','tibial-plateau'),
 'posterior-cruciate-ligament':('medial-femoral-condyle','tibial-plateau'),
 'medial-collateral-ligament':('medial-femoral-condyle','tibial-plateau'),
 'lateral-collateral-ligament':('lateral-femoral-condyle','fibular-head'),
 'medial-patellar-retinaculum':('patella','medial-femoral-condyle'),
 'lateral-patellar-retinaculum':('patella','lateral-femoral-condyle'),
 'patellar-ligament':('patella','tibial-plateau'),
 'medial-meniscus':('tibial-plateau','tibial-plateau'),
 'lateral-meniscus':('tibial-plateau','tibial-plateau'),
 'acetabular-labrum':('acetabular-rim','acetabular-rim'),
 'transverse-acetabular-ligament':('acetabular-labrum','acetabular-labrum'),
}

def mean(ring):
    return tuple(sum(pt[i] for pt in ring)/len(ring) for i in range(3))

def barycentric(q, a, b, c):
    u,v,w=p.sub(b,a),p.sub(c,a),p.sub(q,a)
    d00,d01,d11=p.dot(u,u),p.dot(u,v),p.dot(v,v)
    d20,d21=p.dot(w,u),p.dot(w,v)
    divisor=d00*d11-d01*d01
    y=(d11*d20-d01*d21)/divisor
    z=(d00*d21-d01*d20)/divisor
    return 1-y-z,y,z

def measure(mounted,report):
    source=a.HERE/mounted/'export/components'
    geometries={f.stem:decode_geometry(f) for f in source.glob('*.10d')}
    anatomy=p.parts()
    variant=mounted.rsplit('-',1)[-1]
    design=json.loads((a.HERE/f'attachment-fits-{variant}.json').read_bytes()) if variant in ('g','i','j','k') else {'profiles':{},'witnesses':{}}
    contacts={}
    for side in p.SIDES:
        for suffix,(start,end) in CONTACTS.items():
            key=side+'-'+suffix
            region='hip' if suffix in p.HIP else 'knee'
            profile=anatomy[suffix]
            if mounted.endswith('-b'):profile=p.correction(suffix,profile)
            if mounted.endswith(('-c','-d')):profile=p.refit(suffix,profile,mounted.endswith('-d'))
            rings,*_=design['profiles'].get(key) or p.rings_for(profile,side,region)
            verts,faces=geometries[key]
            entries={}
            for k,(ring,host) in enumerate(zip((rings[0],rings[-1]),(start,end))):
                centre=mean(ring)
                actual=min(verts,key=lambda v:dist(v,centre))
                target=side+'-'+host
                points,triangles=geometries[target]
                nearby=sorted(range(len(triangles)),key=lambda j: min(dist(points[i],actual) for i in triangles[j]))[:50]
                best=[]
                for j in nearby:
                    t=triangles[j]
                    q=tuple(points[i] for i in t)
                    w=closest_point(actual,*q)
                    best.append((dist(w,actual),j,w,barycentric(w,*q)))
                distance,face,surface,weights=min(best)
                endpoint='origin' if k==0 else 'insertion'
                entry={'anatomicalHost':target,'hostPin':a.pin(source/(target+'.10d')),
                          'nativeTerminalMetres':actual,'nativeHostMetres':surface,'nativeHostTriangle':face,
                          'nativeFaceBarycentric':weights,'terminalToHostClearanceMetres':distance}
                fit=design['witnesses'].get(key,{}).get(endpoint)
                if fit:
                    actual_radius=max(dist(v,centre) for v in ring)
                    patch=[v for v in set(verts) if dist(v,centre)<=actual_radius+.00003 and abs(p.dot(p.sub(v,centre),fit['normal']))<=.000024]
                    q=tuple(points[i] for i in triangles[fit['hostFace']])
                    observed=[dist(v,closest_point(v,*q)) for v in patch]
                    assert observed and len(patch)>=8,(key,endpoint,len(patch))
                    entry['terminalPatch']={'nativeTerminalVertexCount':len(patch),'nativeTerminalToHostPatchMinM':min(observed),
                        'nativeTerminalToHostPatchMaxM':max(observed),'nativeHostTriangle':fit['hostFace'],
                        'nominalSupportPatchRadiusM':fit['patchRadiusM'],'authoredTerminalRadiusM':actual_radius,
                        'nativeTerminalPatchCentroidM':mean(patch)}
                entries[endpoint]=entry
            contacts[key]={'nativeGeometry':a.pin(source/(key+'.10d')),'witnesses':entries}
    a.save(a.HERE/report,{'nativeContacts':contacts,'scope':'Geometric terminal-to-host surface witnesses in the same drawing frame, measured at one actual encoded vertex per terminal. The recorded clearances distinguish apposition from finite preparation gaps.'})

if __name__=='__main__':
    measure(*sys.argv[1:])
