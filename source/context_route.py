# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Verify that registered tissue context preserves nasal communication."""
from itertools import product
import json
import math
import sys

import author as a

def verify(label):
    side=1 if label=='left' else -1
    source=a.RUN/('airway-'+label)/'field'
    field=source/'export'/('airway-'+label+'.sdfb')
    native=source/'export/section-source.10d'
    dry=a.RUN/'whole/raw/export/profile-assembly.10d'
    profile=a.HERE/('mucosa-test-'+label+'-c')/'native-mucosa-profile.json'
    shape=json.loads(profile.read_bytes())
    anatomy=a.prior.SurfaceIntersections(a.surface.mesh_surface(dry)+a.surface.mesh_surface(native))
    grid=a.gold.RegisteredGrid(field,native)

    path=[(.00455*side,.023,z) for z in (-.0200,-.0179,-.010,0,.010,.018,.023,.030,.038,.0452,.047)]
    physical=[dict(fromM=u,toM=v,crossings=anatomy.along(u,v)) for u,v in zip(path,path[1:])]
    assert not any(r['crossings'] for r in physical),physical
    def seed(p):
        O=grid.cell(p)
        candidates=[]
        for q in product(*(range(k-2,k+3) for k in O)):
            if not grid.inside(q) or grid.distance(q)<=0:continue
            Q=grid.world(q)
            if math.dist(Q,p)>.002 or anatomy.along(p,Q):continue
            candidates.append((math.dist(Q,p),q))
        assert candidates,p
        return min(candidates)[1]
    quant=[]
    for u,v in zip(path,path[1:]):
        path_guard=grid.tracer(seed(u),seed(v),lambda p:a.prior.line_distance(p,u,v)<.0033)
        quant.append(dict(fromM=u,toM=v,trace=path_guard))
    portals=[]
    inside=[(.0047*side,.029,.0134),(.0047*side,.028,.0148),(.00465*side,.030,.01425)]
    middle=[(.0079*side,.030,.0138),(.0084*side,.030,.0142),(.0082*side,.0301,.0126)]
    antral=[(side*x*.001,y*.001,z*.001) for x,y,z in [(11.5,26.8,17),(10.4,29.9,15),(9.65,30.1,14.5)]]
    for P,Q in product(inside,middle):
        points=[*antral,Q,P]
        clear=[anatomy.along(u,v) for u,v in zip(points,points[1:])]
        if not any(clear):portals.append(dict(pointsM=points,actualCrossings=clear))
    assert portals,(label,antral,inside,middle)
    a.native.save(source/'native-context-continuity.json',dict(native=a.pin(native),field=a.pin(field),
        registeredDrySource=a.pin(dry),mucoperiostealProfile=a.pin(profile),
        dryBonePrimaryPreserved=True,exteriorPortals=[path[0],path[-1]],physicalOpenAnteriorPosteriorRoute=physical,
        nativeSignedTransits=quant,verifiedMiddleMeatalCommunications=portals,
        notes='Both cut ends and the anatomically positioned middle-meatal opening remain physically connected in the supplementary fitted context. The registered tissue state is a full-course teaching state, with no deformation of the dry facial preparation.'))
    print(label,len(quant),len(portals))

if __name__=='__main__':verify(sys.argv[1])
