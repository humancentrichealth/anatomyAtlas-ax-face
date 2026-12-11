# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native bicondylar motion with two executable MRP1 teaching poses."""
import json
import math
import struct
from collections import defaultdict
from itertools import product

import author as a

def mdelta(points,affected,axis,angle,advance,drop):
    co,si=math.cos(angle),math.sin(angle)
    result={}
    for i in affected:
        x,y,z=points[i]
        yy,zz=y-axis[1],z-axis[2]
        result[i]=(0,axis[1]+co*yy-si*zz-drop-y,axis[2]+si*yy+co*zz+advance-z)
    return result

def replay_bundle():
    primary=a.RUN/'whole/raw/export/profile-assembly.10d'
    root=a.RUN/'motion'
    points,faces=a.native.decode_geometry(primary)
    comp=primary.parent/'components'
    movable=['mandible','left-inferior-alveolar-neurovascular-bundle','right-inferior-alveolar-neurovascular-bundle']
    bones=[p for name in movable for p in a.native.decode_geometry(comp/(name+'.10d'))[0]]
    def key(p):return tuple(round(10000*x) for x in p)
    bins=defaultdict(list)
    for p in bones:bins[key(p)].append(p)
    ids=[]
    for i,p in enumerate(points):
        x,y,z=key(p)
        if any(math.dist(p,q)<.000005 for dx,dy,dz in product((-1,0,1),repeat=3) for q in bins[(x+dx,y+dy,z+dz)]):
            ids.append(i)
    assert len(ids)==len(bones),(len(ids),len(bones))
    pivot=(0,.001,-.046)
    anchors={'left-temporomandibular-joint':[.052,pivot[1],pivot[2]],
             'right-temporomandibular-joint':[-.052,pivot[1],pivot[2]],'mandible':[(0,pivot[1],pivot[2])[i] for i in range(3)]}
    definitions={'bicondylar-opening-8deg':(8.,.0008,.00065),
                 'bicondylar-opening-15deg-with-anterior-glide':(15.,.0036,.0013)}
    controls={}
    retained={}
    probe=min(ids,key=lambda i:math.dist(points[i],(0,-.032,.033)))
    checks={}
    for name,(degree,advance,drop) in definitions.items():
        delta=mdelta(points,ids,pivot,math.radians(degree),advance,drop)
        moved=[tuple(x+y for x,y in zip(p,delta.get(i,(0.,0.,0.)))) for i,p in enumerate(points)]
        proof=a.native.intersection_screen((moved,faces))
        assert not proof['properNonAdjacentCrossings'],(name,proof['properNonAdjacentCrossings'][:8])
        controls[name]=delta
        retained[name]=moved
        checks[name]=dict(angleDegrees=degree,sharedCondylarAnteriorGlideM=advance,sharedCondylarInferiorGlideM=drop,
             incisalCrestStartM=points[probe],incisalCrestMovedM=moved[probe],incisalInferiorMoveM=points[probe][1]-moved[probe][1],
             unchangedBoneVertexCount=len(points)-len(ids),intersection=proof)
    rows=a.header()
    rows.append(a.loft('reader_anchor',[[(-2,0,-2),(2,0,-2),(2,0,2),(-2,0,2)],[(-2,3,-2),(2,3,-2),(2,3,2),(-2,3,2)]]))
    rows.append(a.native.invoke('native_anchor','manifold.compile_10d',f'{{mesh:reader_anchor,entity_iri:"{a.ASSET}#motion-reader"}}'))
    rows.append(a.native.invoke('rig','kinetics.compile_skl2_rig',f'{{source:native_anchor,joints:{a.face_rig()}}}'))
    names=[a.ASSET,*[a.ASSET+'#'+p for p in a.PARTS],
        *[a.ASSET+'#'+s+'-temporomandibular-joint' for s in ('left','right')],*a.CAVITIES.values()]
    names.extend(a.ASSET+'#'+side+'-'+landmark for side in ('left','right') for landmark in
       ('bony-orbit','ethmoid-air-cells','condylar-process','coronoid-process','mandibular-foramen','mental-foramen','inferior-alveolar-neurovascular-bundle'))
    binds=','.join(f'{{iri:"{iri}",world_position_m:{json.dumps(anchors.get(iri.rsplit("#",1)[-1],[0,0,0]))},world_rotor_wxyz:[1,0,0,0]}}' for iri in names)
    fields=[]
    for name,delta in controls.items():
        deltas=','.join(f'{{vertex:{i},position_m:{json.dumps([round(x,9) for x in d])}}}' for i,d in delta.items())
        fields.append(f'{{iri:"{a.ASSET}#{name}",deltas:[{deltas}]}}')
    rows.append(a.native.invoke('moving','kinetics.bind_skin_and_morphs',f'''{{source:"native-rest",rig:rig.rig,binds:[{binds}],
       actor_group_iri:"{a.ASSET}",context_iri:"{a.ASSET}",method:"envelope",falloff_m:0.18,morph_targets:[{','.join(fields)}]}}'''))
    a.native.execute_vibe(root,a.native.source(rows,{'temporomandibular-bicondylar-motion.10d':'moving.container_10d'}),
       'tmj-motion.hmc',[('native-rest','10d',primary)])
    leaf=root/'export/temporomandibular-bicondylar-motion.10d'
    assert a.native.decode_geometry(leaf)==(points,faces)
    payload=a.prior.binary_sections(leaf)
    mid=payload[15]
    sector=[t for t in range(112,len(mid),48) if struct.unpack_from('<H',mid,t+8)[0]==0x201]
    assert len(sector)==1
    o=sector[0]
    sec=struct.unpack_from('<I',mid,o+20)[0]
    start,length=struct.unpack_from('<QQ',mid,o+28)
    data=payload[sec][start:start+length]
    assert data[:4]==b'MRP1',data[:16]
    # Parse the exact typed binary, then replay each MRP1 position delta.
    magic,version,num,verts,flags,scale=struct.unpack_from('<4sHHIIf',data)
    assert (magic,version,num,verts)==(b'MRP1',1,2,len(points)) and flags&1
    assert payload[16][:4]==b'SKL1'
    decoded=[{},{}]
    for dx,dy,dz,_,_,_,slot,_,_,i in struct.iter_unpack('<3h3bB2bI',data[32:]):
        assert i not in decoded[slot]
        decoded[slot][i]=tuple(x*scale/32767 for x in (dx,dy,dz))
    for slot,((name,expected),values) in enumerate(zip(controls.items(),decoded)):
        assert set(expected)==set(values),(name,len(expected),len(values))
        errors=[math.dist(x,values[i]) for i,x in expected.items()]
        assert max(errors)<.00002,(name,max(errors))
        checks[name]['nativeTargetSlot']=slot
        checks[name]['nativeVertexCount']=len(values)
        checks[name]['maxNativeDeltaErrorM']=max(errors)
    a.native.save(root/'native-motion-proof.json',dict(rest=a.pin(primary),nativeMotion=a.pin(leaf),
        axisAnchorsM=anchors,states=checks,scope='Rigid teaching opening and bilateral translation. Articular disc mechanics, contact loads, and therapeutic applicability remain outside scope.'))

if __name__=='__main__':replay_bundle()
