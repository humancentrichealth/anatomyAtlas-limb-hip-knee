# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Build native capsule, osseous/articular and capsuloligamentous leaves in the bilateral metre frame."""
import sys,json
import author as a
import profiles as p

BONE={'proximal-femur','acetabular-rim','tibial-plateau','medial-femoral-condyle','lateral-femoral-condyle',
      'fibular-head','patella','femoral-trochlea','femoral-shaft'}
COLORS={'bone':[.80,.69,.54,1.],'capsule':[.84,.69,.60,1.],'ligament':[.87,.76,.55,1.],
        'labrum':[.71,.37,.43,1.],'meniscus':[.67,.37,.42,1.],'cartilage':[.50,.75,.83,1.],
        'teretis':[.88,.70,.47,1.],'cruciate':[.88,.68,.38,1.]}

def mk(key):return key.replace('-','_')

def loft_profile(name,record):
    rings,mode,samples,caps=record
    return a.loft(name,rings,caps,samples,mode)

def compile_capsules(rows,sides,res,compartments):
    parts=[]
    source=p.capsule_profiles()
    for side in sides:
        for region in compartments:
            wall=mk(side+'-'+region+'-capsule')
            outer=wall+'_fibrous'
            fluid=wall+'_synovial'
            rows.extend([loft_profile(outer,p.rings_for(source[region+'-tissue'],side,region)),
                         loft_profile(fluid,p.rings_for(source[region+'-synovium'],side,region))])
            rows.append(a.inv(wall,'manifold.boolean_3d','{a:'+outer+',b:'+fluid+',op:"difference"}'))
            parts.append((wall,wall,COLORS['capsule']))
    return parts

def rig(source,fitted):
    list_=[{'iri':a.IRI+'#pelvic-frame','swing_twist_rad':[0.,0.,0.,0.]}]
    loops=[]
    for side in p.SIDES:
        hip=len(list_); knee=hip+1; patella=hip+2
        for name,parent,limits,length in [('coxofemoral',0,[.72,.47,-.42,.42],.409),
             ('tibiofemoral',hip,[.12,.085,-.15,1.48],.082),('patellofemoral',knee,[.43,.25,-.21,.21],.042),
             ('hip-synovial-registration',hip,[0.,0.,0.,0.],0.),('knee-synovial-registration',knee,[0.,0.,0.,0.],0.)]:
            list_.append({'iri':a.IRI+'#'+side+'-'+name,'parent':parent,'bone_length_m':length,
                          'swing_twist_rad':limits,'solver_regime':0,'confidence_q8':166,'epistemic_tier':6})
        for key,start,end,ro,left,right in [
           ('foveal-ligament',0,hip,'hip',(.030,.048,.025),(.0065,.056,.026)),
           ('acl',hip,knee,'knee',(-.020,-.027,-.026),(.008,-.056,-.006)),
           ('pcl',hip,knee,'knee',(.022,-.025,-.019),(-.008,-.059,-.035)),
           ('patellar-ligament',patella,knee,'knee',(0.,-.051,.035),(.003,-.083,.008))]:
            role={'foveal-ligament':'ligamentum-teres','acl':'anterior-cruciate-ligament','pcl':'posterior-cruciate-ligament'}.get(key,key)
            actual=fitted.get(side+'-'+role)
            anchors=[tuple(sum(v[i] for v in ring)/len(ring) for i in range(3)) for ring in (actual[0][0],actual[0][-1])] if actual else [p.orient(left,side,ro),p.orient(right,side,ro)]
            loops.append({'iri':a.IRI+'#'+side+'-'+key,'joint_a':start,'joint_b':end,'closure_type':0,
                          'anchor_a_m':anchors[0],'anchor_b_m':anchors[1],
                          'stiffness_n_m':620.,'damping_n_s_m':14.,'rest_angle_rad':0.,
                          'tolerance_m':.001,'provenance_word':6,'flags':0})
    for key,parent in [('hip',1),('knee',2)]:
        list_.append({'iri':a.IRI+'#'+a.TARGETS[key],'parent':parent,'swing_twist_rad':[0.,0.,0.,0.]})
    encode=lambda items:'['+','.join('{'+','.join(k+':'+json.dumps(v,separators=(',',':')) for k,v in j.items())+'}' for j in items)+']'
    return a.inv('rigged','kinetics.compile_skl2_rig','{source:'+source+',joints:'+encode(list_)+',loop_closures:'+encode(loops)+'}')

def solid(tag,mode):
    optical=mode.startswith('optic-')
    final_assembly=mode.startswith('signed-') and mode!='signed-refined' or optical
    variant=mode.rsplit('-',1)[-1]
    fit_name=variant if variant in ('g','i','j','k') else 'e' if mode in ('fit','signed-fitted') else None
    fitted=json.loads((a.HERE/('attachment-fits-'+fit_name+'.json')).read_bytes())['profiles'] if fit_name else {}
    rows=[]
    capsule=compile_capsules(rows,p.SIDES,56,p.REGIONS)
    joints=[]
    bones=[]
    parts=p.parts()
    named=[]
    outputs=[]
    for side in p.SIDES:
        for region in p.REGIONS:
            var=mk(side+'-'+region+'-capsule')
            rows.append(a.encode(var+'_asset',var,a.IRI+'#'+side+'-'+region+'-capsule'))
            outputs.append(f'{{key:"components/{side}-{region}-capsule.10d",resource:{var}_asset}}')
        shaft=p.diaphysis(side)
        if mode in ('refit-c','refit-d','signed-full') or fitted or optical:
            shaft=([ring for ring in shaft[0] if ring[0][1]>=.463],*shaft[1:])
        if mode in ('refit-d','signed-full') or fitted or optical:
            near=shaft[0][0]
            shaft=([[(x,.4616,z) for x,_,z in near],*shaft[0]],*shaft[1:])
        named.append((side+'-femoral-shaft',mk(side+'-femoral-shaft'),shaft,COLORS['bone']))
        for suffix,value in parts.items():
            if mode=='refit':value=p.correction(suffix,value)
            if mode in ('refit-c','refit-d','signed-full') or fitted or optical:value=p.refit(suffix,value,mode!='refit-c')
            region='hip' if suffix in p.HIP else 'knee'
            color=COLORS['bone'] if suffix in BONE else COLORS['labrum'] if 'labrum' in suffix else COLORS['meniscus'] if 'meniscus' in suffix else COLORS['cruciate'] if 'cruciate' in suffix else COLORS['ligament']
            name=side+'-'+suffix
            named.append((name,mk(name),fitted.get(name) or p.rings_for(value,side,region),color))
    for name,var,data,color in named:
        rows.append(loft_profile(var,data))
        rows.append(a.encode(var+'_component',var,a.IRI+'#'+name))
        outputs.append(f'{{key:"components/{name}.10d",resource:{var}_component}}')
        if any(name.endswith('-'+k) for k in BONE):bones.append((name,var,color))
        else:joints.append((name,var,color))
    group=lambda *items:[p for group in items for p in group]
    combined=group(bones,joints)
    views=[('intact_capsular',capsule),('skeletal_reference',bones),
           ('registered_dissection',combined),('capsuloligamentous_tissues',joints)]
    for side in p.SIDES:
        for region,group_ in [('hip',p.HIP),('knee',p.KNEE)]:
            selected=[item for item in combined if item[0].startswith(side+'-') and item[0][len(side)+1:] in group_]
            views.append((side+'_'+region+'_articular_detail',selected))
            hidden={'proximal-femur'} if region=='hip' else {'patella','medial-femoral-condyle','femoral-trochlea'}
            exposed=[item for item in selected if item[0][len(side)+1:] not in hidden]
            views.append((side+'_'+region+'_registered_interior_exposure',exposed))
    for name,parts in views:
        # Shared coordinates are retained by smooth native indexing.
        rows.append(a.display(name,parts).replace('shading:"flat"','shading:"smooth"'))
        outputs.extend([f'{{key:"views/{name}.10d",resource:{name}.container_10d}}',
                        f'{{key:"views/{name}.png",resource:{name}.turntable_png}}'])
    source_mesh='registered_dissection.mesh' if final_assembly else 'intact_capsular.mesh'
    rows.append(a.encode('primary',source_mesh,a.IRI))
    if optical:
        sampled=[]
        for name,var,data,color in named:
            rings,curve,samples,caps=data
            if len(rings)*len(rings[0])*samples>1850 and name.endswith(('proximal-femur','acetabular-rim','tibial-plateau','femoral-condyle')):
                keep=max(12,(len(rings[0])+2)//3)
                rings=[[ring[k*len(ring)//keep] for k in range(keep)] for ring in rings]
                samples=2
            rows.append(loft_profile(var+'_signed_sampler',(rings,curve,samples,caps)))
            sampled.append((name,var+'_signed_sampler',color))
        rows.append(a.assembly('whole_field_sampler',[(name,var) for name,var,_ in sampled]))
        rows.append(a.encode('whole_field_sampling_geometry','whole_field_sampler.mesh',a.IRI+'#whole-field-sampling-geometry'))
        source_mesh='whole_field_sampler.mesh'
        outputs.append('{key:"registration/whole-field-sampling-geometry.10d",resource:whole_field_sampling_geometry}')
    if mode in ('signed','signed-refined') or final_assembly:
        refine=['refinement_bounds:'+json.dumps([[-.17,.765,-.037],[.18,.876,.078]])] if mode=='signed-refined' else None
        rows.append(a.seal('signed_primary',source_mesh,'unassigned-bilateral-joint-control',56,
                           'fibrous-and-articular-boundary','primary',padding=.004,refine=refine))
        rows.append(rig('signed_primary.asset',fitted))
        outputs += [f'{{key:"{a.SLUG}.10d",resource:rigged.container_10d}}',
                    f'{{key:"{a.SLUG}.sdfb",resource:signed_primary.field}}']
    else:outputs += ['{key:"mounted-joint-capsules.10d",resource:primary}']
    a.produce(a.HERE/tag,a.source(rows,outputs),'native-joints.hmc')

def local(tag,side,region):
    rows=[]
    cap=compile_capsules(rows,[side],48,[region])
    name=cap[0][1]
    rows.append(a.seal('sealed',name,a.TARGETS[region],48,'fibrous-and-articular-boundary',padding=.004))
    export=['{key:"joint.10d",resource:sealed.asset}','{key:"joint.sdfb",resource:sealed.field}']
    folder=a.HERE/tag
    a.produce(folder,a.source(rows,export),'native-local-joint.hmc')

if __name__=='__main__':
    if len(sys.argv)==3:solid(*sys.argv[1:])
    else:local(*sys.argv[1:])
