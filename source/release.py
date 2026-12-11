# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Keep the accepted anatomy and evidence in a deterministic canonical bundle."""
from pathlib import Path
from hashlib import sha256
import io,json,os,struct,subprocess,sys
import author as a
from topology import read_cbor
from semantics import build,query,regional
from sections import CONTROLS
def ensure(path,value):
    if path.exists():return json.loads(path.read_bytes())
    a.save(path,value);return value


def check_model(folder,leaf,graph,shape):
    env={**os.environ,'SYNTH_INPUT_ROOT':'C:/github','SYNTH_OUTPUT_ROOT':str(a.HERE)}
    fields=[
        ('height_or_length_m',.518,'Derived'),('body_mass_kg','Unknown','Unknown'),
        ('cortical_bmd_g_cm3','Unknown','Unknown'),
        ('kinematic_solver_regime','Synthetic bilateral joint position charts','ModelAssumption'),
        ('joint_swing_twist_limits',[.034,.026,-.012,.012],'ModelAssumption'),
        ('musculotendon_actuation_pathways','Patellofemoral guide and meniscocruciate attachments','ModelAssumption'),
        ('multiscale_strata_l0_l6',['L0','L1','L2','L3','L4','L5','L6QuantumPhysics'],'Derived')]
    arguments={'subject_class':'HumanAnatomy','asset_10d_path':str(leaf),'data_ttl':graph,'shapes_ttl':shape,
               'fields':[{'name':k,'value':v,'claim_basis':b} for k,v,b in fields]}
    messages=[{'jsonrpc':'2.0','id':1,'method':'initialize','params':{'protocolVersion':'2025-03-26',
               'capabilities':{},'clientInfo':{'name':a.PRODUCER,'version':'1'}}},
             {'jsonrpc':'2.0','method':'notifications/initialized'},
             {'jsonrpc':'2.0','id':2,'method':'tools/call','params':{'name':'synth_validate_model','arguments':arguments}}]
    records=subprocess.run([str(a.SYNTH),'mcp'],cwd=folder,env=env,input='\n'.join(map(json.dumps,messages))+'\n',
                 capture_output=True,encoding='utf8',timeout=180,check=True)
    reply=next(r['result'] for r in map(json.loads,filter(lambda l:l.startswith('{'),records.stdout.splitlines())) if r.get('id')==2)
    report=reply.get('structuredContent') or json.loads(reply['content'][0]['text'])
    assert report['status']=='pass' and report['shacl_extension_validation']['conforms'],report
    return report

def authenticate_member_bytes(bundle,output,expected):
    with bundle.open('rb') as stream:
        header=stream.read(64)
        assert header[:4]==b'QBDL'
        index_at,index_size=struct.unpack_from('<QQ',header,12)
        stream.seek(index_at); index=read_cbor(io.BytesIO(stream.read(index_size)))
        entries={r['key']:r for r in index}
        observed={}
        for name in expected:
            member=entries['outputs/'+name]
            stream.seek(member['offset']);blob=stream.read(member['length']);h=sha256(blob).hexdigest()
            assert member['offset']+member['length']<=index_at and h==bytes(member['sha256']).hex()==a.pin(output/name)['sha256']
            observed['outputs/'+name]=h
        return observed


def preview(folder,leaf,bundle,key):
    folder.mkdir(exist_ok=True,parents=True)
    target=folder/'preview'
    if not target.exists():a.native(folder,['preview','--asset',leaf,'--out',target,'--hmc',bundle,'--asset-key',key],'preview.log')
    rec=target/'review-receipt.json'
    report=json.loads(rec.read_bytes())
    assert report['source']['sha256']==a.pin(leaf)['sha256']
    files={r:a.pin(target/(k+'-view-assumed.png')) for r,k in (('front','front'),('side','side'),('threeQuarter','three-quarter'))}
    return files,a.pin(rec)


def pin_row(leaf,folder,bundle):
    return {'leaf':a.pin(leaf),'field':a.pin(leaf.with_suffix('.sdfb')),'bundle':a.pin(bundle),
            'elementVault':a.pin(folder/'element.q42'),'structureVault':a.pin(folder/(a.SLUG+'.q42'))}


def produce_release(whole,mounted,cuts,motion,route_file,mounted_topology,leaf_topology,gap_file,contacts,capsules,rig):
    root=a.HERE
    whole,mounted,cuts,motion=(root/k for k in (whole,mounted,cuts,motion))
    route_file,mounted_topology,leaf_topology,gap_file,contacts,rig=(root/k for k in (route_file,mounted_topology,leaf_topology,gap_file,contacts,rig))
    folder=root/'canonical'
    native=whole/'export'/(a.SLUG+'.10d')
    primary=a.pin(native)
    native_screen=json.loads(leaf_topology.read_bytes())
    assert native_screen['nativeSource']['sha256']==primary['sha256']
    assert native_screen['screen']['crossingPairs']==0
    assert native_screen['topology']['hasSkl2'] and native_screen['topology']['hasSdfb']
    assert native_screen['topology']['meshTriangles']>=6000
    dissection=json.loads(mounted_topology.read_bytes())
    source=mounted/'export/views/registered_dissection.10d'
    assert dissection['nativeSource']['sha256']==a.pin(source)['sha256']
    assert dissection['screen']['crossingPairs']==0,dissection['screen']['crossingPairs']
    amount=cuts/'physical-centroid-replay.json'
    raw=cuts/'descriptor-replay.json'
    controls=json.loads(raw.read_bytes())['sections']
    targets=json.loads(amount.read_bytes())['sections']
    signed=json.loads(route_file.read_bytes())
    occupancy=json.loads(gap_file.read_bytes())['anatomicalJointGaps']
    historical=regional()
    for role,data in signed['localized'].items():
        assert not data['fields'][role]['boundaryReached'],role
    capsule_leaf=root/capsules/'export'/(a.SLUG+'.10d')
    capsule_brick=capsule_leaf.with_suffix('.sdfb')
    assert signed['whole']['nativeField']['sha256']==a.pin(capsule_brick)['sha256']
    assert all(not cell['boundaryReached'] for cell in occupancy.values())
    anatomy={}
    for group in ('components','views'):
        for path in sorted((mounted/'export'/group).glob('*.10d')):
            anatomy[path.stem]={'member':'outputs/'+group+'/'+path.name,**a.pin(path)}
    assert len([key for key in anatomy if 'retinaculum' in key])==4
    from assembly_evidence import match_visual
    located={key:Path(item['path']) for key,item in anatomy.items()
             if item['member'].startswith('outputs/components/') and not key.endswith('-capsule')}
    geometry_scan=folder/'active-native-surface-registration.json'
    if not geometry_scan.exists():
        a.save(geometry_scan,{'nativeDisplay':a.pin(source),'identityTransforms':True,
                             'matchedNativeConstituents':match_visual(source,located)})
    historical_receipt=folder/'retained-regional-detail.json'
    ensure(historical_receipt,historical)
    scope='Bilateral coxofemoral, tibiofemoral and patellofemoral teaching anatomy with discrete capsules, named articular bone regions and connective tissue constituents.'
    bounds=('The complete articulated primary field samples native bones and registered connective tissues before sectioning. Whole fibrous capsule walls have an independent intact same-frame 56 field and display. Both coarse hip escape routes cross actual native walls and belong to the whole-field diagnostic. The four 48 same-frame regional sources provide the selected fluid fields. Native fluid cap centroids exclude measured bone and soft-tissue occupancy. Three-dimensional positive paths additionally reject edges intersecting native capsule and constituent triangle surfaces. The ligand terminal patches and labral apposition are finite geometric fittings. The C-shaped meniscal horn terminals and transverse bridges retain measured preparation clearances. Capsule and exposed-articular modes are separate preparations. Six-coordinate poses are small geometric demonstrations with no clinical load calibration. The earlier verified unilateral regional package remains active as a detail binding.')
    anatomy['intact-capsular-field-registration']={'member':'outputs/registration/intact-capsule-wall-field.10d',**a.pin(capsule_leaf)}
    contact_facts=json.loads(contacts.read_bytes())['nativeContacts']
    graph,shape=build(folder,anatomy,targets,primary,historical,'registered_dissection',bounds,contact_facts)
    specs={native.name:native,native.with_suffix('.sdfb').name:native.with_suffix('.sdfb'),
           **{item['member'][8:]:Path(item['path']) for item in anatomy.values()},
           **{n:folder/n for n in ('element.n3','element.q42',a.SLUG+'.q42','manifest.q42.yaml','element.shacl.ttl','element.shex','element.rules.n3','authorship.n3','native-semantic-replay.json')}}
    specs['registration/intact-capsule-wall-field.sdfb']=capsule_brick
    labral_receipt=root/'labral-native-registration-k.json'
    capsule_alias=root/'native-whole-capsular-alias-witness.json'
    capsule_signer=json.loads(capsule_alias.read_bytes())
    assert capsule_signer['nativeSealedLeaf']['sha256']==a.pin(capsule_leaf)['sha256']
    for path in (amount,raw,route_file,mounted_topology,leaf_topology,geometry_scan,historical_receipt,motion/'function-replay.json',gap_file,contacts,rig,labral_receipt,capsule_alias,root/'attachment-fits-k.json'):
        specs['verification/'+path.name]=path
    for png in (mounted/'export/views').glob('*.png'):
        specs['views/'+png.name]=png
    for path in (motion/'export/poses').glob('*.10d'):
        specs['poses/'+path.name]=path
    plane_reviews={}
    for name,plane in CONTROLS.items():
        row=controls[name]
        assert row['sourceLeaf']['sha256']==primary['sha256']
        assert row['rawRegion1Triangles']>=200
        member=row['nativeMember']
        specs[member[8:]]=Path(row['descriptor']['path'])
        plane_reviews[name]={'member':member,'exactPlaneABCD':plane,'scoreTarget':False,
             'reason':'Prescribed whole-model morphology section; regional sections retain the same metre frame and isolate the named synovial seats.',
             'nativeTissueTriangles':row['rawRegion1Triangles'],'unassignedRawCapTriangles':row['rawRegion2Triangles']}
    held={}
    for name,row in targets.items():
        role=row['role']
        replay=row['nativePhysicalReplay']
        true=replay['qualified']; wall=replay['qualifiedTissueCentroids']
        assert true>=350 and wall>=200 and len(replay['closedNativeContourAreasMm2'])==1,(name,true,wall)
        assert max(x['exactContourCentroids'] for x in replay['connectedPositiveCapGroups'])>=350
        leaf,field=(Path(row[key]['path']) for key in ('sourceLeaf','sourceField'))
        assert row['sourceField']['sha256']==signed['localized'][role]['nativeField']['sha256']
        assert row['sourceLeaf']['sha256']==occupancy[role]['wall']['sha256']
        specs['registered/'+role+'.10d']=leaf
        specs['registered/'+role+'.sdfb']=field
        specs[row['nativeMember'][8:]]=Path(row['descriptor']['path'])
        held[name]={'member':row['nativeMember'],'side':role.split('-')[0],'sourceSha256':row['sourceLeaf']['sha256'],
                    'qualifiedWallTriangles':wall,'genuineLumenTriangles':true,
                    'excludedBoundaryTriangles':row['rawRegion2Triangles']-true,'offTargetComponents':0,
                    'boundaryComparison':a.pin(amount),'planeABCD':row['planeABCD'],
                    'signedCapRasterGroups':len(replay['connectedPositiveCapGroups']),
                    'physicalBoundedContours':len(replay['closedNativeContourAreasMm2']),
                    'sourceMember':'outputs/registered/'+role+'.10d','sourceFieldMember':'outputs/registered/'+role+'.sdfb'}
        reference=CONTROLS['coronal-bilateral-coxofemoral-and-tibiofemoral' if 'hip' in name else 'sagittal-cruciate-patellofemoral-hinge' if 'sagittal' in name else 'axial-bilateral-meniscal-plateaus']
        held[name]['planeRegistration']={'referenceNormalAndOffset':reference,'selectedNormalAndOffset':row['planeABCD'],
              'normalAngleDegrees':0.,'planeOffsetMetres':reference[3]-row['planeABCD'][3]}
    for script in root.glob('*.py'):
        specs['authoring/'+script.name]=script
    folders=[whole,mounted,cuts,motion,*{Path(r['sourceLeaf']['path']).parent.parent for r in targets.values()}]
    for item in sorted(set(folders)):
        specs['authoring/'+item.name+'.vibe']=item/'source.vibe'
    inputs=[]; outputs=[]
    for i,(key,val) in enumerate(specs.items()):
        kind='text' if val.suffix=='.py' else val.suffix[1:]
        short='m'+str(i)
        inputs.append((short,kind,os.path.relpath(val,folder)))
        outputs.append(f'{{key:{json.dumps(key)},kind:{json.dumps(kind)},input:{json.dumps(short)}}}')
    bundle=folder/(a.SLUG+'.hmc')
    export=a.produce(folder,a.source([],outputs),bundle.name,inputs)
    strict=folder/'strict'/bundle.name
    if not strict.exists():
        a.native(strict.parent,['produce','--reopen',bundle,'--out',strict,'--export-dir',strict.parent/'export'],'strict.log')
    assert a.pin(strict)['sha256']==a.pin(bundle)['sha256']
    hashes=authenticate_member_bytes(bundle,export,specs)
    assert hashes==authenticate_member_bytes(strict,strict.parent/'export',specs)
    verify=folder/'strict-member-readback.json'
    ensure(verify,{'canonical':a.pin(bundle),'strict':a.pin(strict),'memberDigests':hashes})
    leaf=export/native.name
    primary_views,receipt=preview(folder,leaf,bundle,'outputs/'+leaf.name)
    active=folder/'registered-display'
    active.mkdir(exist_ok=True)
    resolved=query(active,export/'element.q42',f'SELECT ?key ?hash WHERE {{ <{a.IRI}> <{a.NS}recommendedInteriorDisplay> ?v . ?v <{a.NS}hmcMemberKey> ?key . ?v <{a.NS}sourceSha256> ?hash }}','active-display')
    assert len(resolved)==1
    active_key=resolved[0]['?key']
    assert hashes[active_key]==resolved[0]['?hash']
    interior,a_receipt=preview(active,export/active_key[8:],bundle,active_key)
    vreport=folder/'native-output-verification.json'
    if not vreport.exists():
        report=json.loads(a.native(folder,['verify-outputs',export],'verify-outputs.log'))
        assert report['overall_technical_status']=='pass'
        ensure(vreport,report)
    validation=folder/'native-model-validation.json'
    if not validation.exists():
        ensure(validation,check_model(folder,leaf,graph,shape))
    active_report=active/'native-replay.json'
    ensure(active_report,{'queryReadback':resolved,'nativePreview':a_receipt,'threeViews':interior,'constituentRegistration':a.pin(geometry_scan)})
    refs=[a.pin(path) for path in (amount,route_file,mounted_topology,leaf_topology,geometry_scan,gap_file,contacts,rig,labral_receipt,capsule_alias,
               historical_receipt,motion/'function-replay.json',folder/'native-semantic-replay.json',
               vreport,validation,verify,active_report)]
    five=pin_row(leaf,folder,bundle)
    row={'job':a.JOB,'assetId':a.IRI,'producer':a.PRODUCER,'scope':scope,'openScope':bounds,'mode':'repaired',
         'packageRoot':root.as_posix(),'files':five,'threeViews':primary_views,'strictHmc':a.pin(strict),'reviewEvidence':refs,
         'verifiedRegionalComponents':[historical]}
    selection=root/'selection.json'
    ensure(selection,{'rows':[row]})
    decisions={}
    for region,fragment in a.TARGETS.items():
        kind='hip' if region=='hip' else 'meniscal'
        peers=[value for name,value in held.items() if kind in name]
        first=next(value for value in peers if value['side']=='right')
        second=next(value for value in peers if value['side']=='left')
        exams={name:r for name,r in held.items() if region in targets[name]['role']}
        decisions[a.IRI+'#'+fragment]={**first,'mode':'enclosed','counterparts':[second],
            'allQualifiedSections':exams,'artifacts':[a.pin(amount),a.pin(route_file),a.pin(gap_file)]}
    claims=[a.pin(selection),*five.values(),*refs,*primary_views.values(),receipt,a.pin(strict),*interior.values(),a_receipt]
    claims.extend(a.pin(export/name) for name in specs)
    items={item['path']:{k:item[k] for k in ('path','sha256')} for item in claims}
    ensure(root/'producer-handoff.json',{'job':a.JOB,'assetId':a.IRI,'producer':a.PRODUCER,'scope':scope,'openScope':bounds,
          'selection':a.pin(selection),'selectionSha256':a.pin(selection)['sha256'],'memberKey':'outputs/'+leaf.name,
          'primarySha256':five['leaf']['sha256'],'targetReviews':decisions,'planeReviews':plane_reviews,
          'reopenMatch':True,'artifacts':list(items.values())})


if __name__=='__main__':
    produce_release(*sys.argv[1:])
