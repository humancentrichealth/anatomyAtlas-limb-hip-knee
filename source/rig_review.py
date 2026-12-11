# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native rigid six-coordinate tests of the bilateral skeletal registration."""
import json, math, sys
import author as a
import profiles as p
from topology import decode_geometry,inspect_leaf
from crossings import surface_pair_screen

def rotate(q,r):
    x,y,z=q
    rx,ry,rz=r
    c,s=math.cos,math.sin
    x,y,z=x*c(rz)-y*s(rz),x*s(rz)+y*c(rz),z
    x,y,z=x*c(ry)+z*s(ry),y,-x*s(ry)+z*c(ry)
    return x,y*c(rx)-z*s(rx),y*s(rx)+z*c(rx)

def make(tag,mounted):
    source=a.HERE/mounted/'export/components'
    folder=a.HERE/tag
    operations=[]; outputs=[]; registered={}
    anatomy=p.parts()
    for side in p.SIDES:
        for region,name in [('hip','proximal-femur'),('knee','tibial-plateau'),('patellofemoral','patella')]:
            part=side+'-'+name
            key=part.replace('-','_')
            leaf=source/(part+'.10d')
            pivot=p.orient((.0,.059,.026) if region=='hip' else (.0,-.0503,-.020) if region=='knee' else (0.,-.031,.035),side,'hip' if region=='hip' else 'knee')
            sign=-1 if side=='right' else 1
            delta=(sign*.00035,-.0025,.00055) if region=='knee' else (sign*.0003,.0004,.0006)
            r=(.021 if region=='hip' else .033,sign*.009,sign*.012)
            translation=[round(q+d-after,9) for q,d,after in zip(pivot,delta,rotate(pivot,r))]
            profile=anatomy[name]
            if mounted.endswith('-b'):profile=p.correction(name,profile)
            if mounted.endswith(('-c','-d')):profile=p.refit(name,profile,mounted.endswith('-d'))
            rings,mode,samples,caps=p.rings_for(profile,side,'hip' if region=='hip' else 'knee')
            operations.append(a.loft(key,rings,caps,samples,mode))
            arguments='{title:'+json.dumps(part+' six-coordinate teaching test')+',parts:[{key:'+json.dumps(part)+',mesh:'+key+',rotation:'+json.dumps(r)+',translation:'+json.dumps(translation)+',color:[0.8,0.7,0.55,1.0],shading:"smooth"}]}'
            operations.append(a.inv(key+'_motion','manifold.sweep_assembly_profile',arguments))
            member='poses/'+part+'.10d'
            outputs.append(f'{{key:{json.dumps(member)},resource:{key}_motion.container_10d}}')
            registered[side+'-'+region]={'source':a.pin(leaf),'member':member,
                'referencePivotMetres':pivot,'translationAtReferenceMetres':delta,'rotationRadiansXYZ':r,'nativeWorldTranslationMetres':translation}
    export=a.produce(folder,a.source(operations,outputs),'motion-check.hmc')
    for role,row in registered.items():
        leaf=export/row['member']
        reference,faces=decode_geometry(a.long_path(row['source']['path']))
        moving,moved_faces=decode_geometry(leaf)
        assert len(reference)==len(moving) and faces==moved_faces
        curve=row['rotationRadiansXYZ']
        shift=row['nativeWorldTranslationMetres']
        errors=[math.dist(p.add(rotate(x,curve),shift),y) for x,y in zip(reference,moving)]
        assert max(errors)<.000009,(role,max(errors))
        row.update({'sourcePose':row['source'],'movedPose':a.pin(leaf),'maxVertexErrorM':max(errors),
                    'sampledVertexDisplacementsM':[math.dist(x,y) for x,y in zip(reference[:8],moving[:8])]})
        side,region=role.split('-')
        opposing={'hip':('acetabular-rim','acetabular-labrum'),
                  'knee':('lateral-femoral-condyle','medial-femoral-condyle','lateral-meniscus','medial-meniscus'),
                  'patellofemoral':('femoral-trochlea','lateral-femoral-condyle','medial-femoral-condyle')}[region]
        native_pairs={}
        for key in opposing:
            reference_leaf=source/(side+'-'+key+'.10d')
            v,t=decode_geometry(reference_leaf)
            surfaces=surface_pair_screen([*moving,*v],[*moved_faces,*[tuple(x+len(moving) for x in f) for f in t]],report_limit=1000)
            cross=sum(x['triangles'][0]<len(moved_faces)<=x['triangles'][1] for x in surfaces['firstCrossings'])
            native_pairs[key]={'source':a.pin(reference_leaf),'properCrossings':cross,'testedTrianglePairs':surfaces['testedPairs']}
            assert cross==0,(role,key,cross)
        row['opposingArticularClearanceTests']=native_pairs
    a.save(folder/'function-replay.json',{'motionTests':registered,
        'scope':'Small component motions in six pose coordinates about model landmarks. These sample motions do not validate cartilage mechanics or loaded kinematics.'})

if __name__=='__main__':
    make(*sys.argv[1:])
