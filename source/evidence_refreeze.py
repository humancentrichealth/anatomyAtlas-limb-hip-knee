# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Bind corroborated section counts and explicit preparation clearances."""
import json, shutil
import author as a

root=a.HERE
old=root/'history/de3a9494fceb2306'
old.mkdir(parents=True,exist_ok=True)
for name in ('selection.json','producer-handoff.json','match-receipt.json'):
    if not (old/name).exists():
        shutil.copyfile(root/name,old/name)
def read(path):
    return json.loads(path.read_bytes())
def replace(name,value):
    tmp=root/(name+'.pending')
    a.save(tmp,value)
    tmp.replace(root/name)

primary=root/'cuts-full-k/physical-centroid-replay.json'
secondary=root/'supervisor/independent-hip-knee-centroids.json'
diaphysis=root/'diaphyseal-preparation-fit-k.json'
comparison=root/'corroborated-native-section-counts-k.json'
producer=read(primary)['sections']
independent=read(secondary)['sections']
assert set(producer)==set(independent)
counts={}
for key,row in producer.items():
    peer=independent[key]
    assert row['sourceLeaf']['sha256']==peer['capsule']['sha256']
    assert row['sourceField']['sha256']==peer['field']['sha256']
    assert row['descriptor']['sha256']==peer['descriptor']['sha256']
    first=row['nativePhysicalReplay']['qualified']
    second=peer['physicallyQualifiedTriangles']
    counts[key]={'member':row['nativeMember'],'sourceSha256':row['sourceLeaf']['sha256'],
        'producerGenuineLumenTriangles':first,'independentGenuineLumenTriangles':second,
        'absoluteBoundaryClassificationDifference':abs(first-second),
        'conservativeGenuineLumenTriangles':min(first,second)}
assert sorted(v['conservativeGenuineLumenTriangles'] for v in counts.values())==[782,783,2034,2046,2325,2325]
a.save(comparison,{'producerReplay':a.pin(primary),'independentReplay':a.pin(secondary),'sections':counts,
    'qualification':'Report the lower independently reproduced count at each section. The exact native descriptors and score masks remain available for both methods.'})
evidence=[a.pin(p) for p in (diaphysis,comparison,secondary)]
by_member={r['member']:r for r in counts.values()}
selection=read(old/'selection.json')
row=selection['rows'][0]
row['openScope']+=' The separately prepared femoral display shaft has nearest proximal clearances of 1.148 mm right and 1.198 mm left, and 0.600 mm to each separately prepared distal condyle bilaterally.'
row['reviewEvidence'].extend(evidence)
row['corroboratedNativeCounts']=counts
replace('selection.json',selection)
handoff=read(old/'producer-handoff.json')
handoff['selection']=a.pin(root/'selection.json')
handoff['selectionSha256']=handoff['selection']['sha256']
handoff['openScope']=row['openScope']
handoff['diaphysealPreparationEvidence']=evidence[0]
handoff['corroboratedCountsEvidence']=evidence[1]
for decision in handoff['targetReviews'].values():
    for item in (decision,*decision['counterparts'],*decision['allQualifiedSections'].values()):
        pair=by_member[item['member']]
        raw=item['genuineLumenTriangles']+item['excludedBoundaryTriangles']
        item.update({k:v for k,v in pair.items() if k not in ('sourceSha256','member')})
        item['genuineLumenTriangles']=pair['conservativeGenuineLumenTriangles']
        item['excludedBoundaryTriangles']=raw-item['genuineLumenTriangles']
        item['boundaryComparison']=evidence[1]
    decision['artifacts'].extend(evidence[1:])
items={x['path']:x for x in handoff['artifacts']}
for pin in (handoff['selection'],*evidence):
    items[pin['path']]={k:pin[k] for k in ('path','sha256')}
handoff['artifacts']=list(items.values())
replace('producer-handoff.json',handoff)
