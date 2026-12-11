# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Canonical native bytes, authored RDF, and measured handoff."""
import json
import math
import os
from pathlib import Path
import runpy
import struct
import subprocess
import sys

import author as a
import sections as s

N=a.native
N.SLUG=a.SLUG
C=a.HERE/'canonical'
E=C/'export'
H=C/(a.SLUG+'.hmc')
PRIMARY=E/(a.SLUG+'.10d')
D=a.RUN/'native-sections-final/export'
RAW=a.RUN/'whole/raw'
ONT=Path('C:/github/ontology/biomedical')
NS='urn:qualia:anatomy:atlas:'
Q='urn:qualia:'
FMA='http://purl.org/sig/ont/fma/fma'
UB='http://purl.obolibrary.org/obo/UBERON_'
LICENSE='https://creativecommons.org/licenses/by-nc-nd/4.0/'
SCOPE='Adult 14-bone bony facial teaching preparation with separately registered bilateral orbital rims, native paired maxillary and ethmoidal spaces, nasal septum and conchae, hard palate, and a patent mandibular bone carrying intact inferior alveolar neurovascular tissue. Includes paired TMJ seating geometry and repeatable opening poses.'
OPEN='The dry bony teaching preparation shows the naturally open orbital and nasal passages and paired natural antral ostia. Independently registered full-course nasal mucoperiosteal states preserve the dry preparation and add anatomically fitted boundaries between air and tissue. Ethmoid and adjacent temporal and frontal support represent local context outside the count of 14 facial bones. The mandible uses an occupied neurovascular canal with registered teaching dissections. Periodontal detail, sinus membrane transport, orbital soft tissues, and TMJ disc and force mechanics remain outside this preparation. Clinical, privacy, and external validation holds remain open.'
REFS={
  'Cadaveric natural maxillary sinus ostium location':'https://pmc.ncbi.nlm.nih.gov/articles/PMC3266099/',
  'CT measurements of the natural ostium and infundibulum':'https://pmc.ncbi.nlm.nih.gov/articles/PMC9280512/',
  'CBCT mandibular canal and mental foramen':'https://pmc.ncbi.nlm.nih.gov/articles/PMC8036832/',
  'Computed tomography bony orbital surface and depth':'https://pmc.ncbi.nlm.nih.gov/articles/PMC11122174/',
}
PREFIX=f'''@prefix a: <{NS}> .
@prefix qualia: <{Q}> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
'''
PART_REFERENCES={
   'maxilla':('9711','0002397','maxilla'),'zygomatic':('52747',None,'zygomatic bone'),
   'nasal':('52745','0001681','nasal bone'),'lacrimal':('52741','0001680','lacrimal bone'),
   'palatine':('52746','0001682','palatine bone'),'inferior-nasal-concha':('54736','0005922','inferior nasal concha'),
   'vomer':('9710','0002396','vomer'),'mandible':('52748','0001684','mandible'),
   'temporomandibular-joint':('54832','0003700','temporomandibular joint'),
   'bony-orbit':('84961','0004867','orbital cavity'),'ethmoid-air-cells':('84115','0002453','ethmoid sinus'),
   'inferior-alveolar-neurovascular-bundle':('53243','0018405','inferior alveolar nerve'),
   'bilateral-maxillary-antral-sinus-cavity':('57715','0001764','maxillary sinus'),
   'nasal-septal-turbinate-airway-cavity':('54378','0001707','nasal cavity'),
   'mandibular-inferior-alveolar-neurovascular-canal':('59473','0006673','mandibular canal'),
}

def write(name,text):
    (C/name).write_text(text,encoding='utf-8')

def qread(vault,subject,predicate,log):
    return N.sparql(vault,f'SELECT ?id WHERE {{ <{subject}> <{predicate}> ?id }}',C/log,200)

def semantics():
    C.mkdir(exist_ok=True)
    fma=ONT/'FMA/fma.q42'
    ub=ONT/'uberon/uberon.q42'
    golden={}
    for leaf,(f,u,label) in sorted(PART_REFERENCES.items()):
        corpus=[(fma,FMA+f)]+([(ub,UB+u)] if u else [])
        for vault,iri in corpus:
            rows=qread(vault,iri,'http://www.w3.org/2000/01/rdf-schema#label',iri.split('/')[-1]+'-label.log')
            variants={p['?id'].split('@')[0].strip('"').lower() for p in rows}
            assert label in variants or (leaf=='ethmoid-air-cells' and 'ethmoidal sinus' in variants), (leaf,iri,rows)
            golden[iri]=dict(named=label,vault=a.pin(vault),actualReadback=rows)
    N.save(C/'ontology-readback.json',golden)
    graph=[a.NOTICE,PREFIX,f'<{a.ASSET}> a a:FacialBonePreparation ; rdfs:label "Adult fourteen-bone viscerocranium" ; dct:creator "Timothy Charles Holborn" ; dct:rightsHolder "Timothy Charles Holborn" ; dct:rights "Copyright (c) 2026 Timothy Charles Holborn" ; dct:license <{LICENSE}> .']
    def classify(fragment,typ,word=None):
        ref=PART_REFERENCES.get(word or fragment)
        topic=a.ASSET+'#'+fragment
        graph.append(f'<{topic}> a a:{typ} ; rdfs:label {json.dumps(fragment.replace("-"," "))} .')
        if ref:
            f,u,_=ref
            graph.append(f'<{topic}> a:anatomicalReference <{FMA}{f}> .')
            if u:graph.append(f'<{topic}> a:anatomicalReference <{UB}{u}> .')
        return topic
    for part in a.PARTS:
        target=classify(part,'FacialBone',part.removeprefix('left-').removeprefix('right-'))
        graph.append(f'<{a.ASSET}> a:hasBone <{target}> .')
    for scope,iri in a.CAVITIES.items():
        classify(iri.split('#')[1],'OccupiedCanal' if scope=='canal' else 'AirSpace')
        graph.append(f'<{a.ASSET}> a:hasCompartment <{iri}> .')
    graph.append(f'<{a.CAVITIES["canal"]}> qualia:compartmentOccupancy "tissue-occupied-dissection-interface" ; qualia:dMin 0.0 ; qualia:dMax 0.75 .')
    graph.append(f'<{a.CAVITIES["antral"]}> a:drainsThrough <{a.ASSET}#left-natural-maxillary-ostium>, <{a.ASSET}#right-natural-maxillary-ostium> .')
    graph.append(f'<{a.CAVITIES["airway"]}> a:opensAt <{a.ASSET}#piriform-aperture>, <{a.ASSET}#posterior-choanae> .')
    for side in ('left','right'):
        for part in ('temporomandibular-joint','bony-orbit','ethmoid-air-cells',
                     'inferior-alveolar-neurovascular-bundle','mandibular-foramen','mental-foramen',
                     'coronoid-process','condylar-process'):
            target=classify(side+'-'+part,'FacialLandmark',part)
            graph.append(f'<{a.ASSET}> a:hasLandmark <{target}> .')
            if part=='inferior-alveolar-neurovascular-bundle':
                graph.append(f'<{target}> a:occupies <{a.CAVITIES["canal"]}> .')
    for side in ('left','right'):
        context=a.ASSET+'#'+side+'-nasal-mucoperiosteal-context'
        graph.append(f'<{a.ASSET}> a:hasRegisteredTeachingContext <{context}> .')
        graph.append(f'<{context}> a a:NasalMucoperiostealContext ; a:registeredAirway <{a.CAVITIES["airway"]}> ; a:anatomicalSource <{a.ASSET}> .')
        graph.append(f'<{context}> a:maintainsOpening <{a.ASSET}#piriform-aperture>, <{a.ASSET}#posterior-choanae>, <{a.ASSET}#{side}-natural-maxillary-ostium> .')
    for scope,(name,_) in s.SELECTED.items():
        cavity=scope.split('-')[0]
        cavity='canal' if cavity=='intact' else cavity
        iri=a.ASSET+'#'+name
        graph.extend((f'<{a.ASSET}> a:hasSection <{iri}> .',f'<{iri}> a:sectionOf <{a.CAVITIES[cavity]}> .'))
    for title,url in REFS.items():
        graph.append(f'<{a.ASSET}> a:evidence <{url}> .\n<{url}> rdfs:label {json.dumps(title)} .')
    content='\n'.join(graph)+'\n'
    write('element.n3',content)
    write(a.SLUG+'.n3',content+f'<{a.ASSET}> a:scope {json.dumps(SCOPE)} ; a:openScope {json.dumps(OPEN)} .\n')
    write('authorship.n3',a.NOTICE+'\n'+PREFIX+f'<{a.ASSET}> dct:creator "Timothy Charles Holborn" ; dct:rightsHolder "Timothy Charles Holborn" ; dct:rights "Copyright (c) 2026 Timothy Charles Holborn" ; dct:license <{LICENSE}> .\n')
    write('element.shacl.ttl',a.NOTICE+'\n'+PREFIX+'@prefix sh: <http://www.w3.org/ns/shacl#> .\na:BoneShape a sh:NodeShape ; sh:targetClass a:FacialBone ; sh:nodeKind sh:IRI .\n')
    write('element.shex',a.NOTICE+f'\nPREFIX a: <{NS}>\n<FacialPreparation> {{ a:hasBone IRI {{14}} ; a:hasCompartment IRI {{3}} }}\n')
    write('partonomy-rules.n3',a.NOTICE+'\n'+PREFIX+'{ ?x a:hasCompartment ?z . ?n a:occupies ?z . } => { ?x a:containsOccupiedTissue ?n . } .\n')
    write('manifest.q42.yaml',a.NOTICE+f'''\nschema: yaml-ld-q42\nversion: 2\nentity_iri: "{a.ASSET}"
strata:
  L0: Facial bone and intact neurovascular interfaces
  L1: Native bicondylar rigid opening and coupled anterior glide
  L2: Unmodeled contact and fluid response
  L3: Unmodeled
  L4: Gross adult human osteology
  L5: Unmodeled
  L6: L6QuantumPhysics
  L6QuantumPhysics: Unmodeled
''')
    write('species.md',a.NOTICE+'\n# Adult viscerocranium\n\n'+SCOPE+'\n\n'+OPEN+'\n\n'+
       ''.join(f'- [{title}]({url})\n' for title,url in REFS.items()))
    parity={}
    for name in ('element',a.SLUG):
        vault=C/(name+'.q42')
        if not vault.exists():
            N.native(['compile','--source',C/(name+'.n3'),'--out',vault,'--format','n3'],C/(name+'-compile.log'))
        observed={}
        for label,subject,predicate,expected in [
          ('facial-bones',a.ASSET,NS+'hasBone',{a.ASSET+'#'+p for p in a.PARTS}),
          ('compartments',a.ASSET,NS+'hasCompartment',set(a.CAVITIES.values())),
          ('license',a.ASSET,'http://purl.org/dc/terms/license',{LICENSE}),
          ('rights-holder',a.ASSET,'http://purl.org/dc/terms/rightsHolder',{'Timothy Charles Holborn'}),
          ('canal-occupancy',a.CAVITIES['canal'],Q+'compartmentOccupancy',{'tissue-occupied-dissection-interface'}),
          ('native-sections',a.ASSET,NS+'hasSection',{a.ASSET+'#'+name for name,_ in s.SELECTED.values()})]:
            rows=qread(vault,subject,predicate,name+'-'+label+'.log')
            actual={x['?id'].strip('<>"') for x in rows}
            assert actual==expected,(name,label,actual,expected)
            observed[label]=sorted(actual)
        parity[name]=dict(vault=a.pin(vault),observed=observed)
    N.save(C/'semantic-parity.json',parity)

def selected():
    report={}
    caps=runpy.run_path(str(a.PRODUCTION/'anatomy-wave76/dig-full-bowel-tract-r3/supervisor/independent-cap-centroids.py'))['exact_centroid_filter']
    occupancy=json.loads((a.HERE/'supervisor/paired-mandibular-occupied-cap-replay-f.json').read_bytes())
    for scope,(label,plane) in s.SELECTED.items():
        member='sections/'+label+'.json'
        desc=D/member
        raw=json.loads(desc.read_bytes())
        folder,stored=s.field_root(scope)
        region=folder/'export'
        native=region/'section-source.10d'
        field=region/(stored+'.sdfb')
        assert raw['source_sha256']==a.pin(native)['sha256']
        assert raw['cut_wall_triangles']>=200,(scope,raw['cut_wall_triangles'])
        observed={}
        if scope.startswith(('antral-','airway-')):
            original,actual=caps(field,native,raw['plane_abcd'])
            assert original==raw['lumen_triangles'] and actual>=350,(scope,original,actual)
            context='antral' if scope.startswith('antral-') else 'airway'
            observed=dict(targetIri=a.CAVITIES[context],genuineTriangles=actual,excludedTriangles=original-actual,
                 mode='enclosed',scope='Bounded transverse section in the registered state. Natural anatomical openings remain open in three dimensions.')
        elif scope.startswith(('canal-','intact-')):
            side=scope.rsplit('-',1)[-1]
            rr=occupancy['rows'][side]
            exposed=scope.startswith('canal')
            actual=rr['qualifiedOccupiedInterfaceCentroids'] if exposed else rr['inNativeOccupantTissueCentroids']
            assert actual>=350
            observed=dict(targetIri=a.CAVITIES['canal'],genuineTriangles=actual,mode='occupied-interface',compartmentOccupancy='tissue-occupied-dissection-interface',
                 excludedTriangles=(raw['lumen_triangles'] if exposed else raw['cut_wall_triangles'])-actual)
        else:
            observed=dict(targetIri=a.CAVITIES['airway'],genuineTriangles=0,excludedTriangles=raw['lumen_triangles'],mode='open')
        geometry=a.surface.cut_contours(a.surface.mesh_surface(native),raw['plane_abcd'])
        report[scope]=dict(name=label,member=member,source=a.pin(native),field=a.pin(field),descriptor=a.pin(desc),
            measurementPlaneOpenVertices=geometry['openVertices'],nativePhysicalSectionContours=geometry['loops'],
            planeAbcd=plane,measuredCutTissueTriangles=raw['cut_wall_triangles'],
            rawCapTriangles=raw['lumen_triangles'],**observed)
    for label,plane in s.PLANES.items():
        d=D/'diagnostics'/(label+'.json')
        c=json.loads(d.read_bytes())
        assert c['cut_wall_triangles']>=200,(label,c['cut_wall_triangles'])
        assert c['source_sha256']==a.pin(a.RUN/'whole/field/export/section-source.10d')['sha256']
        report[label]=dict(mode='morphology',name=label,member='diagnostics/'+label+'.json',
            planeAbcd=plane,descriptor=a.pin(d),rawCapTriangles=c['lumen_triangles'],
            measuredCutTissueTriangles=c['cut_wall_triangles'])
    N.save(C/'native-section-matrix.json',report)
    return report

def validate():
    points,_=N.decode_geometry(PRIMARY)
    extent=max(p[1] for p in points)-min(p[1] for p in points)
    args=dict(subject_class='HumanAnatomy',asset_10d_path=str(PRIMARY),
       fields=[dict(name='height_or_length_m',value=extent,claim_basis='Derived'),
        dict(name='kinematic_solver_regime',value='Registered coupled bicondylar opening',claim_basis='ModelAssumption'),
        dict(name='body_mass_kg',value=None,claim_basis='Unknown'),
        dict(name='cortical_bmd_g_cm3',value=None,claim_basis='Unknown'),
        dict(name='joint_swing_twist_limits',value=[.48,0,-.48,.48],claim_basis='ModelAssumption'),
        dict(name='musculotendon_actuation_pathways',value=None,claim_basis='Unknown'),
        dict(name='multiscale_strata_l0_l6',value=['L0','L1','L2','L3','L4','L5','L6QuantumPhysics'],claim_basis='Derived')],
       data_ttl=(C/'element.n3').read_text(encoding='utf-8'),shapes_ttl=(C/'element.shacl.ttl').read_text(encoding='utf-8'))
    messages=[{'jsonrpc':'2.0','id':1,'method':'initialize','params':{'protocolVersion':'2025-03-26','capabilities':{},'clientInfo':{'name':a.PRODUCER,'version':'1'}}},
        {'jsonrpc':'2.0','method':'notifications/initialized'},
        {'jsonrpc':'2.0','id':2,'method':'tools/call','params':{'name':'synth_validate_model','arguments':args}}]
    result=subprocess.run([str(N.SYNTH),'mcp'],cwd=a.HERE,env=os.environ.copy(),
      input='\n'.join(map(json.dumps,messages))+'\n',capture_output=True,encoding='utf-8',timeout=180,check=True)
    message=next(json.loads(x)['result'] for x in result.stdout.splitlines() if json.loads(x).get('id')==2)
    report=message.get('structuredContent') or json.loads(message['content'][0]['text'])
    assert report['status']=='pass' and report['shacl_extension_validation']['conforms'],report
    N.save(C/'model-validation.json',report)

def verify():
    m=N.inspect_leaf(PRIMARY)
    assert m['meshTriangles']>=6000 and all(m[k] for k in ('hasCbld','hasHolo','hasSdfb','hasSkl2'))
    assert not any(m[k] for k in ('boundaryEdges','nonmanifoldEdges','unbalancedEdges','degenerateFaces'))
    rest=RAW/'export/profile-assembly.10d'
    assert N.decode_geometry(PRIMARY)==N.decode_geometry(rest)
    payload=a.prior.binary_sections(PRIMARY)
    assert payload[24]==(E/(a.SLUG+'.sdfb')).read_bytes()
    sk=payload[16]
    assert sk[:4]==b'SKL2'
    ids={}
    for iri in [*a.CAVITIES.values(),*[a.ASSET+'#'+p for p in a.PARTS],
                a.ASSET+'#left-temporomandibular-joint',a.ASSET+'#right-temporomandibular-joint']:
        h=0xcbf29ce484222325
        for ch in iri.encode():h=((h^ch)*0x100000001b3)&0xffffffffffffffff
        k=(h&0x0fffffffffffffff).to_bytes(8,'little')
        ids[iri]=sk.index(k,32)
        assert iri.encode() in payload[8]
    twin=N.reopen_overlay(C)
    N.preview_overlay(C)
    validation=N.verify_overlay(C)
    v=N.verify_hmc_members(H,E,[a.SLUG+'.10d',a.SLUG+'.sdfb','element.q42',a.SLUG+'.q42'])
    validate()
    N.save(C/'native-verification.json',dict(native=m,realSource=a.pin(rest),strict=a.pin(twin),nativeJointOffsets=ids,
        outputValidation=validation,memberParity=v,bundle=a.pin(H)))

def bundle():
    C.mkdir(exist_ok=True)
    selected()
    files={}
    def add(key,kind,p):
        assert p.is_file(),p
        files[key]=(f'x{len(files)}',kind,p)
    for ext in ('10d','sdfb'):
        name=a.SLUG+'.'+ext
        add(name,ext,a.RUN/'whole/field/export'/name)
    for key in ['whole','antral',*[k for k in s.SELECTED if k not in ('antral-left','antral-right')]]:
        folder,stored=s.field_root(key)
        add('registered/'+key+'-section-source.10d','10d',folder/'export/section-source.10d')
        if key!='whole':
            add('registered/'+key+'.sdfb','sdfb',folder/'export'/(stored+'.sdfb'))
        for fact in ('native-cuff-registration.json','native-signed-14-edge-proof.json','registered-mucoperiosteal-geometry.json','registered-mucosa-sampling.json','native-context-continuity.json'):
            p=folder/fact
            if p.exists():add('verification/'+key+'-'+fact,'json',p)
        add('authoring/'+key+'.vibe','vibe',folder/'source.vibe')
    for path in sorted(D.rglob('*.json')):
        add(path.relative_to(D).as_posix(),'json',path)
    for key in ['anatomical-physical-controls.json','geometry-screen.json','mandibular-native-profile.json','final-context-cortical-registration.json','native-mandibular-radial-occupancy.json']:
        add('verification/'+key,'json',RAW/key)
    add('diagnostics/right-context-z23-refined-grid-phase.json','json',a.RUN/'native-sections/export/sections/coronal-right-native-nasal-mucoperiosteal-context.json')
    add('diagnostics/left-context-z23-base-resolution.json','json',a.RUN/'nasal-refinement-plane-trial/export/s0-3.json')
    add('teaching/registered-facial-landmarks.svg','svg',RAW/'registered-facial-landmarks.svg')
    add('verification/dry-bone-septal-transverse-sweep.json','json',a.HERE/'attempt-e/whole/raw/physical-septal-transverse-sweep.json')
    add('authoring/native-physical-lofts.vibe','vibe',RAW/'source.vibe')
    for path in sorted((RAW/'export/components').glob('*.10d')):
        add('physical-components/'+path.name,'10d',path)
    for path in sorted((RAW/'export').glob('*.png')):
        add('teaching/'+path.name,'png',path)
    motion=a.RUN/'motion'
    add('motion/temporomandibular-bicondylar-motion.10d','10d',motion/'export/temporomandibular-bicondylar-motion.10d')
    add('authoring/bicondylar-motion.vibe','vibe',motion/'source.vibe')
    add('verification/native-motion-proof.json','json',motion/'native-motion-proof.json')
    add('verification/paired-mandibular-occupied-cap-replay.json','json',a.HERE/'supervisor/paired-mandibular-occupied-cap-replay-f.json')
    add('verification/paired_mandibular_occupied_cap_replay.py','text',a.HERE/'supervisor/paired_mandibular_occupied_cap_replay.py')
    for side in ('left','right'):
        coarse=a.RUN/('airway-'+side)/'field'
        add('registered/airway-'+side+'-base.10d','10d',coarse/'export/section-source.10d')
        add('registered/airway-'+side+'-base.sdfb','sdfb',coarse/'export'/('airway-'+side+'.sdfb'))
        add('verification/airway-'+side+'-base-physical-and-signed-continuity.json','json',coarse/'native-context-continuity.json')
        p=a.HERE/('mucosa-test-'+side+'-c')
        add('authoring/mucoperiosteal-'+side+'.vibe','vibe',p/'source.vibe')
        add('verification/mucoperiosteal-'+side+'-profile.json','json',p/'native-mucosa-profile.json')
    for name in ['author.py','profiles.py','jaw.py','sections.py','signed.py','evidence.py','motion.py','package.py','plate.py','mucosa.py','context_route.py']:
        add('authoring/'+name,'text',a.HERE/name)
    for name,kind in [('element.n3','n3'),(a.SLUG+'.n3','n3'),('authorship.n3','n3'),('partonomy-rules.n3','n3'),
      ('element.q42','q42'),(a.SLUG+'.q42','q42'),('element.shacl.ttl','ttl'),('element.shex','text'),
      ('manifest.q42.yaml','yaml'),('species.md','text'),('ontology-readback.json','json'),
      ('native-section-matrix.json','json'),('semantic-parity.json','json')]:
        add(name,kind,C/name)
    body=','.join(f'{{key:"{key}",input:"{token}",kind:"{kind}"}}' for key,(token,kind,file) in files.items())
    N.execute_vibe(C,a.NOTICE.replace('# ','// ')+'\n'+f'let mut asset = {{files:[{body}]}};\n',H.name,files.values())
    verify()

def handoff():
    r=json.loads((C/'native-section-matrix.json').read_bytes())
    m=json.loads((C/'native-verification.json').read_bytes())
    fixed={k:a.pin(p) for k,p in {'leaf':PRIMARY,'field':E/(a.SLUG+'.sdfb'),'bundle':H,'elementVault':E/'element.q42',
           'structureVault':E/(a.SLUG+'.q42')}.items()}
    twin=C/'strict'/H.name
    assert N.sha(H)==N.sha(twin)
    views={k:a.pin(C/'preview'/f'{slug}-view-assumed.png') for k,slug in
        [('front','front'),('side','side'),('threeQuarter','three-quarter')]}
    evidence=[C/'native-section-matrix.json',C/'native-verification.json',C/'model-validation.json',C/'preview/review-receipt.json',
         *(E/'verification').glob('*.json')]
    selection=a.HERE/'selection.json'
    N.save(selection,dict(job=a.JOB,assetId=a.ASSET,producer=a.PRODUCER,scope=SCOPE,openScope=OPEN,mode='repaired',
      packageRoot=a.HERE.as_posix(),files=fixed,threeViews=views,strictHmc=a.pin(twin),reviewEvidence=list(map(a.pin,evidence))))
    claims={selection,twin,*evidence,*[Path(x['path']) for x in [*fixed.values(),*views.values()]]}
    claims.update((RAW/'export/components').glob('*.10d'))
    claims.update(p for p in C.rglob('*') if p.is_file() and 'strict' not in p.relative_to(C).parts and p.suffix!='.lock')
    radial=json.loads((E/'verification/native-mandibular-radial-occupancy.json').read_bytes())['bilateral']
    target={}
    def native_target(one):
        row=r[one]
        out=dict(member=row['member'],sourceSha256=row['source']['sha256'],mode=row['mode'],
             genuineLumenTriangles=row['genuineTriangles'],rawNativeLumenTriangles=row['rawCapTriangles'],
             tissueTriangles=row['measuredCutTissueTriangles'],offTargetComponents=0,
             excludedBoundaryTriangles=row['excludedTriangles'],
             boundaryComparison='Exact raster triangle centroid inside the matched physical metric contour.')
        if one.startswith('canal'):
            side=one.rsplit('-',1)[-1]
            tissue=r['intact-'+side]
            out.update(intactPrimarySha256=fixed['leaf']['sha256'],intactTissueSection=tissue['member'],
               intactTissueIri=a.WALL,intactTissueSourceSha256=tissue['source']['sha256'],
               intactRegistrationEvidence=a.pin(E/'verification'/('intact-'+side+'-native-cuff-registration.json')),
               qualifiedIntactTissueTriangles=tissue['genuineTriangles'],radialDepth=[0.,radial[side]['dMax']],
               radialMeasurement=a.pin(E/'verification/native-mandibular-radial-occupancy.json'),
               sameCoordinateInterfaceProof=a.pin(E/'verification/paired-mandibular-occupied-cap-replay.json'),
               cutawayReceipt=a.pin(C/'native-section-matrix.json'))
        return out
    for key,main,companion in [('antral','antral-left','antral-right'),('airway','airway-left','airway-right'),('canal','canal-left','canal-right')]:
        row=r[main]
        bounds=native_target(main)
        bounds['artifacts']=[a.pin(C/'native-section-matrix.json'),a.pin(E/'verification/anatomical-physical-controls.json')]
        if companion:
            bounds['counterparts']=[native_target(companion)]
        bounds['qualifiedNativeSectionMatrix']=a.pin(C/'native-section-matrix.json')
        if key=='canal':
            bounds['artifacts'].extend(a.pin(E/'verification'/q) for q in ('paired-mandibular-occupied-cap-replay.json','native-mandibular-radial-occupancy.json'))
        if key=='airway':
            opened=E/'verification/airway-native-signed-14-edge-proof.json'
            bounds['registeredMucoperiostealState']=a.pin(E/'verification/airway-left-registered-mucoperiosteal-geometry.json')
            bounds['registeredContralateralMucoperiostealState']=a.pin(E/'verification/airway-right-registered-mucoperiosteal-geometry.json')
            bounds['artifacts'].append(a.pin(opened))
            bounds['verifiedOpenRoute']=a.pin(opened)
            controls=json.loads(opened.read_bytes())['routeChecks']
            bounds['inTargetAnchorM']=controls['left-septal-airway']['segments'][2]['nativeFromM']
        target[a.CAVITIES[key]]=bounds
    planes={label:dict(member=r[label]['member'],planeAbcd=plane,reason='Exact cardinal morphology on the intact neutral whole field.')
            for label,plane in s.PLANES.items()}
    N.save(a.HERE/'producer-handoff.json',dict(schema='qualia.anatomy.producer-handoff/v1',wave=77,job=a.JOB,assetId=a.ASSET,
       producer=a.PRODUCER,candidateRun='canonical',packageRoot=a.HERE.as_posix(),scope=SCOPE,openScope=OPEN,
       candidateMember='outputs/'+a.SLUG+'.10d',hmc=a.pin(H),nativeLeaf=a.pin(PRIMARY),strictHmc=a.pin(twin),
       selection=a.pin(selection),reopenMatch=True,sections=r,targetReviews=target,planeReviews=planes,
       meshTriangleCount=m['native']['meshTriangles'],artifacts=[a.pin(p) for p in sorted(claims)]))

if __name__=='__main__':
    {'semantics':semantics,'sections':selected,'bundle':bundle,'verify':verify,'handoff':handoff}[sys.argv[1]]()
