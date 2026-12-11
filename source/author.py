# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native profile lofts adapted from the Wave 59A and Wave 76 producer chain."""
import importlib.util
import json
import os
from pathlib import Path
import sys

import profiles
import jaw

HERE=Path(__file__).resolve().parent
PRODUCTION=HERE.parent.parent
os.environ['SYNTH_OUTPUT_ROOT']=str(HERE)
os.environ['SYNTH_INPUT_ROOT']='C:/github'
os.environ['PYTHONDONTWRITEBYTECODE']='1'

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

prior=load('wave76',PRODUCTION/'anatomy-wave76/dig-full-bowel-tract-r3/author.py')
native=prior.native
native.HERE=HERE
surface=prior.surface
gold=prior.gold
ASSET='urn:qualia:anatomy:medical-atlas:craniofacial:adult-reference:female-complete-viscerocranium-fourteen-facial-bones-orbits-nasal-turbinates-maxillary-ethmoid-sinuses-and-mandible-tmj-skl2:r2'
SLUG=ASSET.split(':')[-2]
JOB='AX-FACE'
PRODUCER='w77-p1-ax-cranium-face-complete-skull'
NOTICE='# Copyright (c) 2026 Timothy Charles Holborn\n# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/'
WALL=ASSET+'#viscerocranial-bone-and-intact-tissue'
NEUTRAL=ASSET+'#unclassified-open-void'
CAVITIES={
    'antral':ASSET+'#bilateral-maxillary-antral-sinus-cavity',
    'airway':ASSET+'#nasal-septal-turbinate-airway-cavity',
    'canal':ASSET+'#mandibular-inferior-alveolar-neurovascular-canal',
}
PARTS=[f'{side}-{bone}' for side in ('left','right') for bone in
       ('maxilla','zygomatic','nasal','lacrimal','palatine','inferior-nasal-concha')]+['vomer','mandible']
RUN=HERE/os.environ.get('W77_FACE_RUN','attempt-f')

def pin(p):return native.pin(p)

def metre(rings):
    return [[[round(x*.001,9) for x in p] for p in reversed(ring)] for ring in rings]

def loft(tag,rings):
    return native.invoke(tag,'manifold.loft',f'{{sections:{json.dumps(metre(rings),separators=(",",":"))},interpolation:"linear",caps:true}}')

def header():
    return [NOTICE.replace('# ','// '),'requires [capability("capability.invoke")];']

def face_rig():
    names=[(ASSET,None,0)]
    names.extend((ASSET+'#'+p,0,0) for p in PARTS)
    jaw=1+PARTS.index('mandible')
    names.extend((ASSET+'#'+side+'-temporomandibular-joint',jaw,.48) for side in ('left','right'))
    names.extend((v,jaw if k=='canal' else 0,0) for k,v in CAVITIES.items())
    names.extend((ASSET+'#'+side+'-'+landmark,jaw if landmark in ('condylar-process','coronoid-process','mandibular-foramen','mental-foramen') else 0,0)
        for side in ('left','right') for landmark in ('bony-orbit','ethmoid-air-cells','condylar-process','coronoid-process','mandibular-foramen','mental-foramen','inferior-alveolar-neurovascular-bundle'))
    rows=[]
    for iri,parent,limit in names:
        rest=f'parent:{parent},bone_length_m:0.020,' if parent is not None else ''
        rows.append(f'{{iri:"{iri}",{rest}swing_twist_rad:[{limit},0,{-limit},{limit}],epistemic_tier:6,confidence_q8:165}}')
    return '['+','.join(rows)+']'

def colour(name):
    if name.endswith('neurovascular-bundle'):return [.51,.26,.22,1]
    if 'context' in name or 'ethmoid' in name:return [.64,.69,.71,1]
    if name.endswith('concha') or name=='vomer':return [.85,.73,.54,1]
    return [.88,.84,.73,1]

def assemble(rows,entries):
    definition=[]
    for name,var in entries:
        definition.append(f'{{key:"{name}",semantic_id:"{ASSET}#{name}",mesh:{var},color:{json.dumps(colour(name))},shading:"smooth"}}')
    rows.append(native.invoke('joined','manifold.sweep_assembly_profile','{title:"Articulated facial preparation",parts:['+','.join(definition)+']}'))

def make(scope,stage):
    rows=header()
    authored=list(profiles.parts())
    if scope=='jaw':
        authored=[p for p in authored if p[0]=='mandible']
    if scope=='antral':
        authored=[p for p in authored if p[0].endswith('-maxilla')]
    if scope=='airway':
        authored=[p for p in authored if any(k in p[0] for k in ('maxilla','ethmoid','palatine','concha','nasal','vomer'))]
    entries=[]
    outputs={}
    for i,(name,rings) in enumerate(authored):
        tag='bone_'+str(i)
        if name=='mandible' and stage!='uncut':
            tag=jaw.mesh_vibe(rows,native.invoke,metre)
        else:
            if name.endswith('-inferior-alveolar-neurovascular-bundle') and stage!='uncut':
                side=1 if name.startswith('left') else -1
                rings=[r[::-1] for r in jaw.plan()[1][side][1]]
            rows.append(loft(tag,rings))
        entries.append((name,tag))
        if stage in ('raw','uncut') and (scope=='jaw' or scope=='whole'):
            clip='component_'+str(i)
            rows.append(native.invoke(clip,'manifold.compile_10d',f'{{mesh:{tag},entity_iri:"{ASSET}#{name}"}}'))
            outputs['components/'+name+'.10d']=clip
    assemble(rows,entries)
    outputs.update({'profile-assembly.10d':'joined.container_10d','profile-assembly.png':'joined.turntable_png'})
    if stage=='field':
        p=scope if scope in CAVITIES else 'canal' if scope=='jaw' else ''
        iri=CAVITIES.get(p,NEUTRAL)
        resolution=56 if scope=='whole' else 48
        entity=ASSET if scope=='whole' else ASSET+'#'+scope+'-section-source'
        rows.append(native.invoke('sealed','manifold.seal_sdf_brick_10d',
            f'{{mesh:joined.mesh,entity_iri:"{entity}",wall_iri:"{WALL}",lumen_iri:"{iri}",resolution:{resolution},padding:0.003,narrow_band_voxels:4.0}}'))
        outputs.update({'section-source.10d':'sealed.asset',(SLUG if scope=='whole' else scope)+'.sdfb':'sealed.field'})
        if scope=='whole':
            rows.append(native.invoke('rigged','kinetics.compile_skl2_rig',f'{{source:sealed.asset,joints:{face_rig()}}}'))
            outputs[SLUG+'.10d']='rigged.container_10d'
    folder=RUN/scope/stage
    native.execute_vibe(folder,native.source(rows,outputs),'profile.hmc')
    if scope in ('jaw','whole') and stage!='uncut':jaw.save_profile(folder/'mandibular-native-profile.json')
    return folder/'export'

def screen(path):
    stats=native.inspect_leaf(path)
    mesh=native.decode_geometry(path)
    result=native.intersection_screen(mesh)
    dest=path.parent.parent/'geometry-screen.json'
    native.save(dest,dict(geometry=pin(path),native=stats,intersection=result))
    print(path.name,stats['meshTriangles'],len(stats['shells']),len(result['properNonAdjacentCrossings']),flush=True)

if __name__=='__main__':
    scope=sys.argv[1]
    stage=sys.argv[2]
    out=make(scope,stage)
    if stage!='field':screen(out/'profile-assembly.10d')
