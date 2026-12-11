# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Decode actual parented native SKL2 and its CBLD string identity witnesses."""
from hashlib import sha256
from io import BytesIO
import re
from struct import unpack_from
import sys
import author as a
from topology import read_cbor

def q_hash(iri):
    result=0xcbf29ce484222325
    for char in iri.encode('utf8'):
        result=((result^char)*0x100000001b3)&0xffffffffffffffff
    return result&0x0fffffffffffffff

def tabs(path):
    raw=a.long_path(path).read_bytes()
    offset,num=unpack_from('<II',raw,56)
    return {raw[k]:raw[s:s+n] for k in range(offset,offset+num*24,24)
            for s,n in [unpack_from('<II',raw,k+4)]}

def verify(path,report):
    sections=tabs(path)
    body=sections[0x10]
    version,flags,joints=unpack_from('<HHH',body,4)
    assert body[:4]==b'SKL2' and version==2 and joints==13
    facts=[]
    for data in sections.values():
        for m in re.finditer(b'CBLD',data):
            k=m.start()
            if len(data)-k<16:
                continue
            v,_,length=unpack_from('<HHI',data,k+4)
            if v==1 and length<=len(data)-k-16:
                payload=read_cbor(BytesIO(data[k+16:k+16+length]))
                if isinstance(payload,dict):
                    facts.extend(payload.get('nquins',[]))
    assert facts
    names=['pelvic-frame']
    for side in ('right','left'):
        names.extend(side+'-'+name for name in ('coxofemoral','tibiofemoral','patellofemoral','hip-synovial-registration','knee-synovial-registration'))
    names.extend(a.TARGETS.values())
    slots={}
    for one,name in enumerate(names):
        k=32+one*64
        uid,parent=unpack_from('<QH',body,k)
        tuple_=unpack_from('<4f',body,k+16)
        iri=a.IRI+'#'+name
        assert uid==q_hash(iri) and iri.encode() in sections[8],(name,uid,hex(q_hash(iri)))
        owner=names[parent] if parent<len(names) else None
        if owner and one:
            pred=q_hash('https://qualiadb.org/ontology/kinematics#parentJoint')
            assert any(fact[:3]==[uid,pred,q_hash(a.IRI+'#'+owner)] for fact in facts),(iri,parent)
        slots[name]={'iri':iri,'slot':one,'parent':owner,'angularLimitsRadians':tuple_}
    for side in ('right','left'):
        assert slots[side+'-coxofemoral']['parent']=='pelvic-frame'
        assert slots[side+'-tibiofemoral']['parent']==side+'-coxofemoral'
        assert slots[side+'-patellofemoral']['parent']==side+'-tibiofemoral'
        assert slots[side+'-hip-synovial-registration']['parent']==side+'-coxofemoral'
        assert slots[side+'-knee-synovial-registration']['parent']==side+'-tibiofemoral'
    assert len(body)>=32+joints*64
    a.save(a.HERE/report,{'primary':a.pin(path),'rigSha256':sha256(body).hexdigest(),'rigVersion':version,
        'nativeParentedJoints':slots,'nquinRows':len(facts),'fieldSha256':sha256(sections[0x18]).hexdigest(),
        'rigTranslationScope':'Geometric Cartesian tests use the same anatomical pivots and signed native poses; the native SKL2 stores the angular limits and parent relationships.'})

if __name__=='__main__':
    verify(a.HERE/sys.argv[1]/'export'/(a.SLUG+'.10d'),sys.argv[2])
