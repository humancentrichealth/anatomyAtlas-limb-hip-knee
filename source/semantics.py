# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Canonical native semantics and bilateral material registration."""
import json
from pathlib import Path
import author as a

LABELS={'proximal-femur':'Proximal femur','acetabular-rim':'Acetabular osseous rim',
        'femoral-trochlea':'Patellar surface of distal femur','patella':'Patellar medial and lateral facets'}
FMA='http://purl.org/sig/ont/fma/fma'
UB='http://purl.obolibrary.org/obo/UBERON_'
MAPPINGS={'right-acetabular-rim':FMA+'16598','right-patella':FMA+'24486',
          'right-coxofemoral':FMA+'35179','right-tibiofemoral':FMA+'35176',
          'right-iliofemoral-superior':FMA+'43022','right-iliofemoral-inferior':FMA+'43022',
          'right-pubofemoral':FMA+'43025','right-ischiofemoral':FMA+'43028',
          'right-ligamentum-teres':FMA+'43235','right-anterior-cruciate-ligament':FMA+'44615',
          'right-posterior-cruciate-ligament':FMA+'44618','right-medial-meniscus':FMA+'44622',
          'right-lateral-meniscus':FMA+'44632','left-acetabular-rim':FMA+'16599','left-patella':FMA+'24487',
          'left-coxofemoral':FMA+'35180','left-tibiofemoral':FMA+'35177',
          'left-iliofemoral-superior':FMA+'43023','left-iliofemoral-inferior':FMA+'43023',
          'left-pubofemoral':FMA+'43026','left-ischiofemoral':FMA+'43029',
          'left-ligamentum-teres':FMA+'43235','left-anterior-cruciate-ligament':FMA+'44616',
          'left-posterior-cruciate-ligament':FMA+'44619','left-medial-meniscus':FMA+'44623',
          'left-lateral-meniscus':FMA+'44633'}
REFS={
    'https://journals.sagepub.com/doi/10.1177/2325967117691480':'Anatomical characterization of ligamentum teres bony and acetabular attachment',
    'https://pubmed.ncbi.nlm.nih.gov/9875936/':'Acetabular labrum and transverse acetabular ligament',
    'https://pmc.ncbi.nlm.nih.gov/articles/PMC9676305/':'Medial patellar retinacular relationships',
    'https://pmc.ncbi.nlm.nih.gov/articles/PMC8834464/':'Patellofemoral ligaments and retinacula',
    'https://pmc.ncbi.nlm.nih.gov/articles/PMC10031007/':'Human knee structure modeling',
}
PREFIX=f"""# {a.COPYRIGHT}
# {a.LICENSE} {a.LICENSE_IRI}
@prefix a: <{a.NS}> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix skos: <http://www.w3.org/2004/02/skos/core#> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
"""
lit=lambda s:json.dumps(s,ensure_ascii=False)
ref=lambda term:'<'+a.IRI+'#'+term+'>'
ROOT='<'+a.IRI+'>'

def text(path,data):
    if path.exists():
        assert path.read_text(encoding='utf8')==data
    else:
        path.parent.mkdir(parents=True,exist_ok=True)
        with path.open('x',encoding='utf8',newline='\n') as out:
            out.write(data)
    return path

def query(directory,vault,body,tag):
    log=directory/(tag+'.log')
    result=log.read_text(encoding='utf8') if log.exists() else a.native(directory,['sparql','--vault',vault,'--query',body,'--format','json','--limit',512],log.name)
    return json.JSONDecoder().raw_decode(result.lstrip())[0]['bindings']

def regional():
    base=Path('C:/github/anatomy')
    directory=base/'working/medical-atlas'
    old=json.loads((directory/'production-wave-78/active-release.json').read_bytes())
    row=next(row for row in old['jobs'] if row['job']==a.JOB)
    expected=json.loads((directory/'production-wave-79-dispatch/regional-sources.json').read_bytes())['jobs'][a.JOB]
    assert expected==[78,row['assetId']]
    for entry in [*row['files'].values(),*row['reviews']]:
        assert a.pin(base/entry['path'])['sha256']==entry['sha256'],entry
    return {'role':'verified-regional-detail-component',**{name:row[name] for name in ('assetId','files','memberKey','scope','openScope','reviews')}}

def build(folder, anatomy, sections, primary, historical, display, scope, contacts):
    lines=[f'{ROOT} a a:BilateralHipKneeComplex ; dct:license <{a.LICENSE_IRI}> ; dct:creator "Timothy Charles Holborn" ; a:sourceSha256 {lit(primary["sha256"])} ; dct:description {lit(scope)} .']
    lines.extend(f'{ROOT} dct:source <{uri}> . <{uri}> rdfs:label {lit(label)} .' for uri,label in REFS.items())
    for role,targ in a.TARGETS.items():
        lines.append(f'{ROOT} a:namedTarget {ref(targ)} . {ref(targ)} a a:PotentialSynovialFluidSpace .')
        for side in ('right','left'):
            name=side+'-'+role+'-synovial-registration'
            lines.append(f'{ref(name)} a a:RegionalSynovialSpace ; a:partOf {ref(targ)} ; a:laterality {lit(side)} .')
    for name,entry in anatomy.items():
        kind='PhysicalConstituent' if entry['member'].startswith('outputs/components/') else 'RegisteredNativeDisplay'
        label=LABELS.get(name[5:] if name.startswith('left-') else name[6:],name.replace('_',' ').replace('-',' '))
        lines.append(f'{ROOT} a:has{kind} {ref(name)} . {ref(name)} a a:{kind} ; rdfs:label {lit(label)} ; a:hmcMemberKey {lit(entry["member"])} ; a:sourceSha256 {lit(entry["sha256"])} .')
    for side in ('right','left'):
        lines.append(f'{ref(side+"-tibiofemoral")} skos:relatedMatch <{UB}0001485> .')
        lines.append(f'{ref(side+"-patellofemoral")} skos:relatedMatch <{UB}0001485> .')
        for stage in ('coxofemoral','tibiofemoral','patellofemoral'):
            joint=ref(side+'-'+stage)
            lines.append(f'{joint} a a:ArticulatedJoint ; a:laterality {lit(side)} ; a:passiveCartesianCoordinateCount 3 ; a:rotationCoordinateCount 3 .')
        for region in ('hip','knee'):
            caps=ref(side+'-'+region+'-capsule')
            lines.append(f'{caps} a a:FibrousSynovialJointCapsule .')
    for name,row in contacts.items():
        for station,value in row['witnesses'].items():
            role=station[0].upper()+station[1:]
            lines.append(f'{ref(name)} a:anatomical{role} {ref(value["anatomicalHost"])} ; a:{station}ModeledGapMetres {value["terminalToHostClearanceMetres"]:.9f} .')
    lines.extend(f'{ref(name)} skos:relatedMatch <{iri}> .' for name,iri in MAPPINGS.items())
    for name,row in sections.items():
        side,role=row['role'].split('-')
        count=row['nativePhysicalReplay']['qualified']
        whole=row['nativePhysicalReplay']['qualifiedTissueCentroids']
        lines.append(f'{ref(name)} a a:NativeSection ; a:sectionOf {ref(side+"-"+role+"-synovial-registration")} ; a:sourceSha256 {lit(row["sourceLeaf"]["sha256"])} ; a:fieldSha256 {lit(row["sourceField"]["sha256"])} ; a:hmcMemberKey {lit(row["nativeMember"])} ; a:qualifiedLumenTriangles {count} ; a:qualifiedWallTriangles {whole} .')
    old='<'+historical['assetId']+'>'
    lines.append(f'{ROOT} a:hasVerifiedRegionalComponent {old} ; a:recommendedInteriorDisplay {ref(display)} . {old} a a:VerifiedRegionalDetailComponent ; a:hmcMemberKey {lit(historical["memberKey"])} .')
    for name,item in historical['files'].items():
        lines.append(f'{old} a:{name}Sha256 {lit(item["sha256"])} .')
    graph=PREFIX+'\n'.join(lines)+'\n'
    n=sum(item['member'].startswith('outputs/components/') for item in anatomy.values())
    shape=PREFIX+f"""@prefix sh: <http://www.w3.org/ns/shacl#> .
a:JointComplexShape a sh:NodeShape ; sh:targetNode {ROOT} ;
  sh:property [ sh:path a:namedTarget ; sh:minCount 2 ; sh:maxCount 2 ; sh:nodeKind sh:IRI ] ;
  sh:property [ sh:path a:hasPhysicalConstituent ; sh:minCount {n} ; sh:nodeKind sh:IRI ] .
"""
    text(folder/'element.n3',graph)
    text(folder/'element.shacl.ttl',shape)
    text(folder/'element.shex',PREFIX+f'<JointComplexShape> {{ a:namedTarget IRI{{2}} ; a:hasPhysicalConstituent IRI{{{n}}} }}\n')
    text(folder/'element.rules.n3',PREFIX+'{ ?cut a:sectionOf ?region . ?region a:partOf ?joint . } => { ?cut a:registeredCutOf ?joint . } .\n')
    text(folder/'authorship.n3',PREFIX+f'{ROOT} dct:creator "Timothy Charles Holborn" ; dct:license <{a.LICENSE_IRI}> .\n')
    strata=['Capsular envelopes and section fields','Bilateral native skeletal rig','Synovial potential space','Molecular details beyond model scope','Bone, fibrocartilage and connective tissues','Reference adult anatomical chart','L6QuantumPhysics']
    manifest=[f'# {a.COPYRIGHT}',f'# {a.LICENSE} {a.LICENSE_IRI}','schema: yaml-ld-q42/v2','id: '+lit(a.IRI),'strata:']
    manifest.extend(f'  {"L"+str(i) if i<6 else "L6QuantumPhysics"}: {lit(v)}' for i,v in enumerate(strata))
    text(folder/'manifest.q42.yaml','\n'.join(manifest)+'\n')
    results={}
    for stem in ('element',a.SLUG):
        vault=folder/(stem+'.q42')
        if not vault.exists():
            a.native(folder,['compile','--source',folder/'element.n3','--out',vault,'--format','n3'],stem+'-compile.log')
        targets=query(folder,vault,f'SELECT ?t WHERE {{ {ROOT} <{a.NS}namedTarget> ?t }}',stem+'-targets')
        parts=query(folder,vault,f'SELECT ?t WHERE {{ {ROOT} <{a.NS}hasPhysicalConstituent> ?t }}',stem+'-parts')
        oldref=query(folder,vault,f'SELECT ?t WHERE {{ {ROOT} <{a.NS}hasVerifiedRegionalComponent> ?t }}',stem+'-regional')
        cuts=query(folder,vault,f'SELECT ?s ?n WHERE {{ ?s <{a.NS}qualifiedLumenTriangles> ?n }}',stem+'-cut-counts')
        assert {r['?t'] for r in targets}=={a.IRI+'#'+t for t in a.TARGETS.values()}
        assert len(parts)==n and [row['?t'] for row in oldref]==[historical['assetId']] and len(cuts)==len(sections)
        results[stem]={'vault':a.pin(vault),'targets':targets,'constituents':parts,'regional':oldref,'scoredCuts':cuts}
    root=Path('C:/github/ontology/biomedical')
    for tag,key,uri,label in [('FMA-right','FMA/fma.q42',FMA+'24486','patella'),('FMA-left','FMA/fma.q42',FMA+'24487','patella'),('UBERON','uberon/uberon.q42',UB+'0001485','knee joint')]:
        rows=query(folder,root/key,f'SELECT ?label WHERE {{ <{uri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label }}',tag+'-native')
        assert any(label in r['?label'].lower() for r in rows),(uri,rows)
        results[tag]={'source':uri,'labels':rows}
    report=folder/'native-semantic-replay.json'
    if not report.exists():
        a.save(report,results)
    return graph,shape
