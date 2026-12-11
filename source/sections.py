# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Exact bilateral morphology controls and true same-frame single joint planes."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json,sys,time
import author as a
import profiles as p
from signed_graph import flood
from subprocess import run

CONTROLS={
 'coronal-bilateral-coxofemoral-and-tibiofemoral':[0.,0.,1.,-.0173],
 'sagittal-cruciate-patellofemoral-hinge':[1.,0.,0.,.088],
 'axial-bilateral-meniscal-plateaus':[0.,1.,0.,-(p.CENTRE_Y['knee']-.0503)]}

def seated(side,region,name):
    if region=='hip':
        plane=[0.,0.,1.,-(.0173+p.CENTRE_Z[side][region])]
    elif name=='hinge':
        target=p.orient((-.0137,0.,0.),side,region)[0]
        plane=[1.,0.,0.,-target]
    else:plane=[0.,1.,0.,-(p.CENTRE_Y['knee']-.0503)]
    key={'hip':'coronal-'+side+'-registered-hip-synovium',
         'hinge':'sagittal-offset-'+side+'-intercondylar-knee-synovium',
         'plateau':'axial-'+side+'-registered-meniscal-synovium'}[name]
    return key,plane

def make(tag,source,indices,only=False):
    defs={}
    leaves={}
    if not only:
        leaves['primary']=a.HERE/source/'export'/(a.SLUG+'.10d')
        defs={k:('primary',v) for k,v in CONTROLS.items()}
    for side in p.SIDES:
        for region in p.REGIONS:
            role=side+'-'+region
            name=indices.get(role,role+'-a')
            leaves[role]=a.HERE/name/'export/joint.10d'
            for kind in ('hip',) if region=='hip' else ('hinge','plateau'):
                key,plane=seated(side,region,kind)
                defs[key]=(role,plane)
    for leaf in leaves.values():
        until=time.monotonic()+1800
        while not leaf.is_file():
            if time.monotonic()>until:raise TimeoutError(leaf)
            time.sleep(5)
    rows=[];outs=[];inputs=[]
    for role,leaf in leaves.items():inputs.append((role,'10d',leaf))
    for i,(key,(role,plane)) in enumerate(defs.items()):
        output='diagnostics' if key in CONTROLS else 'sections'
        var='cut_'+str(i)
        rows.append(a.inv(var,'manifold.configure_interactive_cutaway','{source:'+json.dumps(role)+',plane_abcd:'+json.dumps(plane)+'}'))
        outs.append(f'{{key:"{output}/{key}.json",resource:{var}.descriptor}}')
    folder=a.HERE/tag
    out=a.produce(folder,a.source(rows,outs),'native-joint-sections.hmc',inputs)
    report={}
    for name,(role,plane) in defs.items():
        selected=name not in CONTROLS
        member=('sections/' if selected else 'diagnostics/')+name+'.json'
        path=out/member
        cuts=json.loads(path.read_bytes())
        leaf=leaves[role]
        assert cuts['source_sha256']==a.pin(leaf)['sha256']
        labels={str(g['surface_region']):g['iri'] for g in cuts['pick_groups']}
        if selected:assert labels.get('2')==a.IRI+'#'+a.TARGETS[role.split('-',1)[1]],(name,labels)
        report[name]={'sourceLeaf':a.pin(leaf),'sourceField':a.pin(leaf.with_suffix('.sdfb')),
                      'descriptor':a.pin(path),'nativeMember':'outputs/'+member,'role':role,'planeABCD':plane,
                      'rawRegion1Triangles':cuts['cut_wall_triangles'],'rawRegion2Triangles':cuts['lumen_triangles'],
                      'pickGroups':labels,'acceptedForRoster':selected}
        print(name,cuts['cut_wall_triangles'],cuts['lumen_triangles'],flush=True)
    a.save(folder/'descriptor-replay.json',{'sections':report})

def measures(folder,mounted='mounted-a'):
    name=a.HERE/folder
    data=json.loads((name/'descriptor-replay.json').read_bytes())['sections']
    def measure(entry):
        slug,row=entry
        side,region=row['role'].split('-')
        parts=p.HIP if region=='hip' else p.KNEE
        components=a.HERE/mounted/'export/components'
        available=p.parts()
        occupied=[components/(side+'-'+part+'.10d') for part in sorted(parts.intersection(available))]
        shaft=components/(side+'-femoral-shaft.10d')
        cmd=[sys.executable,'-B',str(a.HERE/'native_cap_replay.py'),row['sourceLeaf']['path'],row['sourceField']['path'],*map(str,row['planeABCD']),*map(str,(*occupied,shaft))]
        raw=run(cmd,capture_output=True,encoding='utf8',cwd='C:/github/synth',check=True,timeout=320)
        body=json.loads(raw.stdout)
        assert row['rawRegion1Triangles']==body['rawTissueTriangles'] and row['rawRegion2Triangles']==body['rawLumenTriangles']
        count=sum(r['exactContourCentroids'] for r in body['connectedPositiveCapGroups'])
        body['qualified']=count
        body['excludedBoundaryTriangles']=row['rawRegion2Triangles']-count
        print(slug,count,body['closedNativeContourAreasMm2'],flush=True)
        return slug,{**row,'nativePhysicalReplay':body}
    with ThreadPoolExecutor(max_workers=6) as pool:
        physical=dict(pool.map(measure,[(k,v) for k,v in data.items() if v['acceptedForRoster']]))
    a.save(name/'physical-centroid-replay.json',{'sections':physical})

if __name__=='__main__':
    if sys.argv[1]=='measure':measures(*sys.argv[2:])
    else:make(sys.argv[1],sys.argv[2],{},len(sys.argv)>3)
