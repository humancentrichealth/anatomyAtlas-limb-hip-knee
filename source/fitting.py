# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Fit local root setbacks and acetabular lining to exact native osseous seats."""
from math import comb,dist,cos,sin,pi
import sys
import author as a
import profiles as p
from topology import decode_geometry
from contact_review import CONTACTS, closest_point, mean
from occupancy_routes import NativeSurface

def closest(point, mesh):
    v,f=mesh
    items=sorted(range(len(f)),key=lambda j:min(dist(point,v[i]) for i in f[j]))[:60]
    return min((closest_point(point,*(v[k] for k in f[j])) for j in items),key=lambda x:dist(x,point))

def local(side,region,point):
    x,y,z=point
    relative=x-p.CENTRE_X[side][region]
    return (relative if side=='right' else -relative,y-p.CENTRE_Y[region],z-p.CENTRE_Z[side][region])

def constrained_rings(surface, original, clearance):
    ring, adjacent=original
    centre=mean(ring)
    axis=p.unit(p.sub(centre,mean(adjacent)))
    target=closest(centre,surface)
    direction=p.sub(centre,target)
    length=dist(centre,target)
    if length<1e-6:
        direction=axis
    else:
        direction=p.mul(direction,1/length)
    root=p.add(target,p.mul(direction,clearance))
    circle=[p.add(root,p.mul(p.sub(v,centre),.16)) for v in ring]
    transition=[p.add(p.mul(old,.38),p.mul(new,.62)) for old,new in zip(ring,circle)]
    return circle,transition


def root_patch(surface, original):
    ring,adjacent=original
    centre=mean(ring)
    points,faces=surface
    choices=sorted(range(len(faces)),key=lambda j:min(dist(centre,points[i]) for i in faces[j]))[:44]
    candidates=[]
    for j in choices:
        triangle=[points[i] for i in faces[j]]
        point=closest_point(centre,*triangle)
        x,y,z=triangle
        raw=p.cross(p.sub(y,x),p.sub(z,x))
        magnitude=dist(raw,(0.,0.,0.))
        if magnitude<1.e-10:
            continue
        normal=p.mul(raw,1/magnitude)
        direction=p.sub(centre,point)
        if p.dot(direction,normal)<.00002:
            continue
        inside=p.add(p.mul(mean(triangle),.5),p.mul(point,.5))
        usable=min(dist(p.cross(p.sub(inside,a),p.sub(b,a)),(0.,0.,0.))/dist(b,a)
                   for a,b in zip(triangle,triangle[1:]+triangle[:1]))
        if usable>.000055:
            candidates.append((dist(inside,centre),inside,normal,usable,j))
    _,point,normal,usable,face=min(candidates)
    root=p.add(point,p.mul(normal,.000032))
    direction=p.unit(p.sub(centre,root))
    basis=p.unit(p.sub(ring[0],centre))
    tangent=p.unit(p.sub(basis,p.mul(normal,p.dot(basis,normal))))
    second=p.cross(normal,tangent)
    if p.dot(second,p.sub(ring[len(ring)//4],centre))<0:
        second=p.mul(second,-1.)
    width=min(.00023,.55*usable)
    circle=[p.add(root,p.mul(p.add(p.mul(tangent,cos(t)),p.mul(second,sin(t))),width)) for t in (2*pi*i/len(ring) for i in range(len(ring)))]
    transition=[p.add(p.mul(old,.54),p.mul(new,.46)) for old,new in zip(ring,circle)]
    return circle,transition,{'hostFace':face,'hostPatchCenter':point,'nominalSeparationM':.000032,'patchRadiusM':width,'direction':direction,'normal':normal}


def framed(curve, starts, ends):
    centres=[mean(ring) for ring in curve]
    first,last=starts[2],ends[2]
    normal0,normal1=first['normal'],last['normal']
    root0,root1=mean(starts[0]),mean(ends[0])
    old=[(c,min(.0035,max(dist(v,c) for v in q))) for c,q in zip(centres,curve)]
    while len(old)>3 and p.dot(p.sub(old[1][0],root0),p.sub(old[1][0],old[0][0]))<=0:
        old.pop(0)
    while len(old)>3 and p.dot(p.sub(root1,old[-2][0]),p.sub(old[-1][0],old[-2][0]))<=0:
        old.pop()
    end_radii=(first['patchRadiusM'],last['patchRadiusM'])
    supports=[(root0,end_radii[0]),(p.add(root0,p.mul(normal0,.00065)),.00038),*old,
              (p.add(root1,p.mul(normal1,.00065)),.00038),(root1,end_radii[1])]
    u=None
    result=[]
    for i,(c,r) in enumerate(supports):
        t=p.unit(p.sub(supports[min(i+1,len(supports)-1)][0],supports[max(0,i-1)][0]))
        if i==0:t=normal0
        elif i==len(supports)-1:t=p.mul(normal1,-1.)
        if u is None:u=(0.,0.,1.) if abs(t[2])<.8 else (0.,1.,0.)
        u=p.unit(p.sub(u,p.mul(t,p.dot(t,u))))
        w=p.cross(u,t)
        result.append([p.add(c,p.add(p.mul(u,r*cos(q)),p.mul(w,r*.64*sin(q)))) for q in (2*pi*k/24 for k in range(24))])
    return result


def quintic(curve, starts, ends, name):
    centres=[mean(ring) for ring in curve]
    w0,w1=starts[2],ends[2]
    root0,root1=mean(starts[0]),mean(ends[0])
    length=dist(root0,root1)
    t0,t1=w0['normal'],w1['normal']
    early,late=centres[len(centres)//4],centres[3*len(centres)//4]
    controls=[root0,p.add(root0,p.mul(t0,min(.007,.21*length))),early,late,p.add(root1,p.mul(t1,min(.007,.21*length))),root1]
    weight=lambda t,d,i:comb(d,i)*t**i*(1-t)**(d-i)
    def sample(control,t):
        degree=len(control)-1
        return tuple(sum(weight(t,degree,j)*q[i] for j,q in enumerate(control)) for i in range(3))
    diffs=[p.mul(p.sub(b,a),5) for a,b in zip(controls,controls[1:])]
    second=[p.mul(p.sub(b,a),4) for a,b in zip(diffs,diffs[1:])]
    rings=[]; u=None
    for k in range(25):
        t=k/24
        base_radius=(1-t)*w0['patchRadiusM']+t*w1['patchRadiusM']
        curve_radius={'ligamentum-teres':.0014,'posterior-cruciate-ligament':.0017,
                      'medial-collateral-ligament':.0016,'iliofemoral-superior':.0018}.get(name,.00155)
        outer=base_radius+curve_radius*sin(pi*t)**1.4
        c=sample(controls,t);v=sample(diffs,t);b=sample(second,t)
        speed=dist(v,(0.,0.,0.));turn=dist(p.cross(v,b),(0.,0.,0.))
        if turn>1e-12 and k not in (0,24):outer=min(outer,.29*speed**3/turn)
        outer=max(.00014,outer)
        tangent=p.unit(v)
        if u is None:u=(0.,0.,1.) if abs(tangent[2])<.8 else (0.,1.,0.)
        u=p.unit(p.sub(u,p.mul(tangent,p.dot(tangent,u))))
        w=p.cross(u,tangent)
        rings.append([p.add(c,p.add(p.mul(u,outer*cos(q)),p.mul(w,outer*.68*sin(q)))) for q in (2*pi*j/20 for j in range(20))])
    return rings

def labrum(rim):
    seq,_,_,_=rim
    anchors=[min(ring,key=lambda point:point[0]) for ring in seq]
    rings=[]
    for k,(x,y,z) in enumerate(anchors):
        before=anchors[max(0,k-1)]
        after=anchors[min(len(anchors)-1,k+1)]
        tangent=p.unit((0.,after[1]-before[1],after[2]-before[2]))
        radial=p.cross((1.,0.,0.),tangent)
        width=.0011+.00045*sin(pi*k/(len(anchors)-1))
        shifted=(x-.00175,y,z)
        ring=[p.add(shifted,p.add((.00145*cos(t),0.,0.),p.mul(radial,width*sin(t))))
              for t in (2*pi*n/32 for n in range(32))]
        rings.append(ring)
    return rings,'linear',2,True

def main(root,fine=False,method='g'):
    folder=a.HERE/root/'export/components'
    table=p.parts()
    output={}
    witnesses={}
    clip=[name for name in CONTACTS if name not in {'acetabular-labrum','transverse-acetabular-ligament','medial-meniscus','lateral-meniscus'}]
    for side in p.SIDES:
        host={name:decode_geometry(folder/(side+'-'+name+'.10d')) for _,pair in CONTACTS.items() for name in pair}
        for name in clip:
            region='hip' if name in p.HIP else 'knee'
            spec=p.refit(name,table[name],True)
            seq,_,_,caps=p.rings_for(spec,side,region)
            start,end=CONTACTS[name]
            if fine:
                left=root_patch(host[start],seq[:2]); right=root_patch(host[end],seq[-1:-3:-1])
                h0,h1=left[2],right[2]
                rings=quintic(seq,left,right,name) if method=='i' else framed(seq,left,right)
                witnesses[side+'-'+name]={'origin':h0,'insertion':h1}
            else:
                c0,t0=constrained_rings(host[start],seq[:2],.00065)
                c1,t1=constrained_rings(host[end],seq[-1:-3:-1],.00065)
                rings=[c0,t0,*seq,t1,c1]
            output[side+'-'+name]=[[[round(o,9) for o in v] for v in ring] for ring in rings],'linear',2,caps
        lining=labrum(table['acetabular-rim'])
        if fine:lining=([[(x-.0018,y,z) for x,y,z in ring] for ring in lining[0]],*lining[1:])
        if method=='i':
            lining=([[(x-.0018,y,z) for x,y,z in ring] for ring in lining[0]],*lining[1:])
            start,end=mean(lining[0][0]),mean(lining[0][-1])
            axis=p.unit(p.sub(end,start))
            u=p.add(start,p.mul(axis,.0016)); v=p.add(end,p.mul(axis,-.0016))
            mid=tuple((x+y)/2 for x,y in zip(u,v))
            arc=[u,p.add(p.add(p.mul(u,.67),p.mul(mid,.33)),(-.0004,-.0018,0.)),p.add(mid,(-.0006,-.0022,0.)),
                 p.add(p.add(p.mul(mid,.34),p.mul(v,.66)),(-.0004,-.0016,0.)),v]
            bridge=p.tube([(*q,.00078,.00068) for q in arc],24)
            output[side+'-transverse-acetabular-ligament']=p.rings_for(bridge,side,'hip')
        output[side+'-acetabular-labrum']=p.rings_for(lining,side,'hip')
    a.save(a.HERE/(f'attachment-fits-{method}.json' if fine else 'attachment-fits-e.json'),{'profiles':output,'witnesses':witnesses,'source':a.pin(folder.parent/'views/skeletal_reference.10d')})

if __name__=='__main__':
    main(sys.argv[1],len(sys.argv)>2,sys.argv[2] if len(sys.argv)>2 else 'g')
