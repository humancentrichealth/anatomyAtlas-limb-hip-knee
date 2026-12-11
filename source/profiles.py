# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native bilateral articulation profiles in one metre frame."""
from math import cos,sin,pi,exp,sqrt
from pathlib import Path
import json,re

GOLD=Path('C:/github/synth/production/anatomy-wave65/limb-hip-knee-cruciate-r2')
WALL=GOLD/'native-u/geometry-probe/source.vibe'
DISSECTION=GOLD/'native-q/dissection/source.vibe'
SIDES=('right','left')
REGIONS=('hip','knee')
CENTRE_X={'right':{'hip':-.104,'knee':-.088},'left':{'hip':.106,'knee':.090}}
CENTRE_Y={'hip':.775,'knee':.467}
CENTRE_Z={'right':{'hip':0.,'knee':0.},'left':{'hip':.0008,'knee':.0012}}
MAPPING={'hip_tissue':'hip-capsular-wall','hip_synovium':'hip-reference-fluid',
         'knee_tissue':'knee-capsular-wall','knee_synovium':'knee-reference-fluid'}
HIP={'proximal-femur','acetabular-rim','iliofemoral-ligament','pubofemoral-ligament','ischiofemoral-ligament',
     'ligamentum-teres','acetabular-labrum','transverse-acetabular-ligament','hip-hyaline-cartilage','iliofemoral-superior','iliofemoral-inferior','pubofemoral','ischiofemoral'}
KNEE={'tibial-plateau','medial-femoral-condyle','lateral-femoral-condyle','anterior-cruciate-ligament',
      'posterior-cruciate-ligament','medial-meniscus','lateral-meniscus','medial-collateral-ligament',
      'lateral-collateral-ligament','medial-patellar-retinaculum','lateral-patellar-retinaculum',
      'patella','femoral-trochlea','fibular-head','patellar-ligament','medial-meniscotibial-root','lateral-meniscotibial-root'}

def read_profiles(path):
    result={}
    expr=r'^let ([a-z0-9_]+) = capability\.invoke\("hypermedia\.manifold\.loft", \{sections:(.+?),interpolation:"([a-z]+)",samples:(\d+),caps:(true|false)\}\);'
    for match in re.finditer(expr,path.read_text(encoding='utf-8-sig'),re.MULTILINE):
        a,b,c,d,e=match.groups()
        result[a.replace('_','-')]=(json.loads(b),c,int(d),e=='true')
    if not result:raise ValueError(path)
    return result

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mul(a,s):return tuple(x*s for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]
def unit(a):return mul(a,1/sqrt(dot(a,a)))

def orient(point,side,region,scale=1.):
    x,y,z=point
    sign=1 if side=='right' else -1
    # Coordinate-authored contralateral chart. Ring order is independently
    # reversed to maintain outward surface orientation. No scaled instance.
    return (CENTRE_X[side][region]+sign*x*scale,CENTRE_Y[region]+y,
            CENTRE_Z[side][region]+z)

def rings_for(data,side,region):
    seq,mode,samples,caps=data
    return [[orient(v,side,region) for v in (ring if side=='right' else ring[::-1])] for ring in seq],mode,samples,caps

def tube(points,n=28):
    out=[]; u=None
    for i,row in enumerate(points):
        p=row[:3]
        t=unit(sub(points[min(i+1,len(points)-1)][:3],points[max(0,i-1)][:3]))
        if u is None:u=(0.,0.,1.) if abs(t[2])<.85 else (0.,1.,0.)
        u=unit(sub(u,mul(t,dot(t,u))))
        v=cross(u,t)
        out.append([add(p,add(mul(u,row[3]*cos(2*pi*j/n)),mul(v,row[4]*sin(2*pi*j/n)))) for j in range(n)])
    return out,'linear',2,True

def profile_y(stations,ellipse,n=40):
    return [[ellipse(station,2*pi*j/n) for j in range(n)] for station in stations],'linear',2,True

def acetabular_labrum():
    seq=[]
    # A C ring on the lunate rim. The inferior notch remains distinct and
    # receives the separate transverse ligament.
    for i in range(31):
        theta=-1.13+i*4.60/30
        cx=.0125-.0009*cos(theta)
        y=.059+.0261*sin(theta)
        z=.026+.0253*cos(theta)
        f=.80+.22*sin(pi*i/30)
        wedge=[(-.0039,-.0011),(-.0028,.0013),(-.0011,.0019),(.0014,.0017),
               (.0028,.0008),(.0031,-.0001),(.0012,-.0026),(-.0004,-.0032),(-.0024,-.0024)]
        seq.append([(cx+f*x,y+f*r*sin(theta),z+f*r*cos(theta)) for x,r in wedge])
    return seq,'linear',2,True

def patella():
    levels=[(-.051,0,.028,.009,.0022),(-.044,0,.033,.016,.004),
            (-.036,.001,.037,.021,.006),(-.028,.001,.041,.022,.0062),
            (-.022,.001,.041,.019,.0057),(-.016,.001,.040,.012,.004),
            (-.011,.001,.038,.006,.002)]
    def plane(row,t):
        y,x,z,w,d=row
        medial_facet=.83+.18*cos(t)
        articular_ridge=max(0.,-sin(t))**3*.0025*exp(-((cos(t)-.15)/.26)**2)
        return x+w*cos(t),y,z+d*medial_facet*sin(t)-articular_ridge
    return profile_y(levels,plane,56)

def trochlea():
    levels=[(-.036,.001,.006,.011,.0038),(-.028,.001,.010,.020,.007),
            (-.019,.001,.014,.023,.009),(-.010,.001,.014,.025,.012),
            (-.001,.001,.012,.024,.010),(.007,.001,.010,.018,.007)]
    def plane(row,t):
        y,x,z,w,d=row
        notch=exp(-((cos(t)-.11)/.31)**2)*max(0.,sin(t))*.0039
        return x+w*cos(t),y,z+d*sin(t)-notch
    rings,_,_,caps=profile_y(levels,plane,52)
    return rings,'linear',2,caps

def supplemental():
    return {
      'acetabular-labrum':acetabular_labrum(),
      'transverse-acetabular-ligament':tube([(.013,.036,.036,.002,.002),(.015,.032,.030,.003,.0028),(.014,.032,.019,.003,.0027),(.013,.039,.010,.002,.0018)]),
      'patella':patella(),'femoral-trochlea':trochlea(),
      'fibular-head':tube([(-.041,-.063,-.024,.007,.007),(-.044,-.071,-.026,.009,.008),(-.047,-.082,-.030,.007,.006),(-.044,-.099,-.032,.004,.005),(-.042,-.113,-.032,.003,.004)]),
      'medial-collateral-ligament':tube([(.042,-.006,-.021,.0021,.0061),(.047,-.019,-.018,.0028,.0073),(.049,-.035,-.015,.0034,.0082),(.047,-.053,-.012,.0026,.0078),(.043,-.077,-.009,.0023,.0058),(.034,-.096,-.007,.002,.0044)]),
      'lateral-collateral-ligament':tube([(-.042,-.010,-.026,.0024,.0029),(-.048,-.025,-.030,.0029,.0030),(-.053,-.041,-.033,.003,.0032),(-.052,-.056,-.031,.003,.0028),(-.048,-.072,-.028,.0021,.0025)]),
      'medial-patellar-retinaculum':tube([(.018,-.029,.039,.002,.0034),(.028,-.026,.035,.0029,.0047),(.040,-.023,.016,.0031,.0050),(.044,-.020,-.004,.0025,.0039)]),
      'lateral-patellar-retinaculum':tube([(-.018,-.031,.041,.0019,.0037),(-.028,-.030,.035,.0026,.0053),(-.040,-.025,.015,.0033,.0052),(-.043,-.022,-.004,.0026,.0040)]),
      'patellar-ligament':tube([(.000,-.051,.035,.012,.0026),(.000,-.062,.028,.011,.0025),(.002,-.073,.016,.009,.0025),(.003,-.083,.008,.008,.0023)]),
    }

def diaphysis(side):
    sign=-1 if side=='right' else 1
    rows=[(.456,.007,-.017,.033,.024),(.475,.010,-.012,.030,.021),(.494,.015,-.007,.019,.016),
          (.519,.019,-.003,.015,.013),(.567,.024,.001,.013,.012),(.610,.029,.004,.012,.012),
          (.652,.034,.009,.012,.012),(.698,.041,.014,.013,.013),(.736,.046,.016,.017,.015),
          (.763,.047,.018,.023,.019),(.778,.046,.018,.026,.022),(.790,.045,.019,.024,.019),
          (.800,.049,.021,.018,.015)]
    seq=[]
    for y,x,z,w,d in rows:
        ring=[(CENTRE_X[side]['knee']+sign*(x+w*cos(t)*(1+.05*cos(3*t))),
                y,z+d*sin(t)) for t in [2*pi*k/48 for k in range(48)]]
        if side=='right':ring.reverse()
        seq.append(ring)
    return seq,'linear',2,True

def parts():
    native=read_profiles(DISSECTION)
    native.update(supplemental())
    return {k:v for k,v in native.items() if k in HIP or k in KNEE}


def correction(name,record):
    seq,mode,samples,caps=record
    # Work in the original anatomical chart before the contralateral transform.
    # Ends retain their named attachment role even when the finite leaf is cropped.
    motions={
        'acetabular-labrum':(-.005,0.,0.),
        'medial-meniscus':(0.,.0014,0.), 'lateral-meniscus':(0.,.0012,0.),
        'iliofemoral-inferior':(0.,0.,.005), 'pubofemoral':(0.,-.005,.001),
        'medial-collateral-ligament':(.006,0.,0.), 'lateral-collateral-ligament':(-.004,0.,0.),
        'medial-patellar-retinaculum':(.003,0.,.002), 'lateral-patellar-retinaculum':(-.003,0.,.002),
        'patellar-ligament':(0.,-.002,.004), 'transverse-acetabular-ligament':(-.003,-.003,0.)}
    trim={
        'ligamentum-teres':(.11,.80), 'anterior-cruciate-ligament':(.18,.98),
        'posterior-cruciate-ligament':(.18,.74), 'iliofemoral-superior':(.13,.84),
        'iliofemoral-inferior':(.20,.85), 'pubofemoral':(.10,.88), 'ischiofemoral':(.13,.87)}
    if name in trim:
        low,high=trim[name]
        last=len(seq)-1
        def ring_at(t):
            u=t*last
            k=min(int(u),last-1)
            return [add(mul(x,1-u+k),mul(y,u-k)) for x,y in zip(seq[k],seq[k+1])]
        seq=[ring_at(low),*[ring for i,ring in enumerate(seq) if low<i/last<high],ring_at(high)]
    if name in motions:
        seq=[[add(v,motions[name]) for v in ring] for ring in seq]
    return seq,mode,samples,caps


def refit(name,record,final=False):
    seq,mode,samples,caps=correction(name,record)
    courses={
        'ligamentum-teres':([(.026,.041,.033),(.017,.039,.032),(.011,.041,.031),(.008,.046,.030),(.006,.051,.028)],.00130),
        'anterior-cruciate-ligament':([(-.008,-.019,-.032),(-.006,-.025,-.027),(-.002,-.033,-.021),(.001,-.042,-.017),(.002,-.052,-.014)],.00145),
        'posterior-cruciate-ligament':([(.007,-.018,-.024),(.005,-.025,-.027),(.003,-.033,-.031),(.000,-.043,-.038),(-.003,-.055,-.046)],.00160),
        'medial-patellar-retinaculum':([(.022,-.029,.041),(.031,-.027,.036),(.041,-.024,.023),(.046,-.020,.005)],.00160),
        'lateral-patellar-retinaculum':([(-.022,-.031,.042),(-.030,-.030,.036),(-.039,-.026,.023),(-.046,-.022,.004)],.00155),
        'patellar-ligament':([(.000,-.0515,.043),(.001,-.061,.038),(.002,-.071,.023),(.003,-.081,.013)],.00185),
        'lateral-collateral-ligament':([(-.043,-.010,-.026),(-.049,-.025,-.031),(-.055,-.042,-.033),(-.055,-.056,-.031),(-.053,-.069,-.027)],.00155),
        'medial-collateral-ligament':([(.047,-.006,-.022),(.053,-.021,-.020),(.054,-.037,-.016),(.051,-.055,-.013),(.046,-.075,-.010),(.044,-.093,-.008)],.00185),
    }
    if name in courses:
        points,w=courses[name]
        if final and name=='medial-patellar-retinaculum':
            points=[(.0235,-.029,.044),(.033,-.027,.037),(.041,-.024,.023),(.046,-.020,.005)]
        if final and name=='medial-collateral-ligament':
            points=[(.049,-.006,-.022),(.055,-.021,-.020),*points[2:]]
        if final and name=='lateral-collateral-ligament':
            points=[*points[:-2],(-.056,-.056,-.031),(-.055,-.069,-.027)]
        return tube([(*v,w*(.68 if i in (0,len(points)-1) else 1.),w*(1.25 if 'retinaculum' in name else 1.0)) for i,v in enumerate(points)])
    if name=='femoral-trochlea':
        stations=[(-.037,.001,.008,.012,.0017),(-.031,.001,.010,.023,.006),(-.022,.001,.010,.025,.006),(-.012,.001,.009,.024,.0050),(-.007,.001,.008,.009,.002)]
        return profile_y(stations,lambda row,t:(row[1]+row[3]*cos(t),row[0],row[2]+row[4]*sin(t)),46)
    if name=='acetabular-labrum':
        return [[(x-.010,y,z) for x,y,z in ring] for ring in seq],mode,samples,caps
    return seq,mode,samples,caps

def capsule_profiles():
    natural=read_profiles(WALL)
    return {k.replace('_','-'):natural[k.replace('_','-')] for k in MAPPING}
