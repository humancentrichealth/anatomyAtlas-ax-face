# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Replay local and whole native fields using exact geometry guards."""
from itertools import product
import json
import math
import sys

import author as a

def proofs(scope):
    native=a.RUN/scope/'field/export'
    field=native/((a.SLUG if scope=='whole' else scope)+'.sdfb')
    leaf=native/'section-source.10d'
    grid=a.gold.RegisteredGrid(field,leaf)
    guard=a.prior.SurfaceIntersections(grid.triangles)
    def coordinates(point,radius=2):
        near=grid.cell(point)
        return [q for q in product(*(range(i-radius,i+radius+1) for i in near))
                if grid.inside(q) and grid.distance(q)>0]
    def match(p,rad=.0055,accept=lambda p:True):
        ordered=sorted((math.dist(grid.world(q),p),q) for q in coordinates(p,3))
        return next((q for d,q in ordered if d<=rad and accept(grid.world(q)) and not guard.along(p,grid.world(q))),None)
    def run(track,width,anchor_radius):
        witnesses=[]
        misses=[]
        for i,(p,q) in enumerate(zip(track,track[1:])):
            u,v=match(p,anchor_radius),match(q,anchor_radius)
            if u is None or v is None:
                misses.append((i,p,q,'physical-anchor-sample')) 
                continue
            try:
                evidence=grid.tracer(u,v,lambda point:a.prior.line_distance(point,p,q)<width)
                witnesses.append(dict(station=i,physicalFromM=p,physicalToM=q,nativeFromM=grid.world(u),nativeToM=grid.world(v),route=evidence))
            except ValueError:
                misses.append((i,p,q,'positive-14-edge-chain'))
        return dict(segments=witnesses,missing=misses)
    p=a.RUN/'whole/raw/anatomical-physical-controls.json'
    data=json.loads(p.read_bytes())
    by_region={}
    def route_data(lines):
        return [r['fromM'] for r in lines]+[lines[-1]['toM']]
    for side in ('left','right'):
        if scope in ('whole','antral'):
            # Seven interior waypoints plus the anatomical aperture. Endpoint
            # at X approximately 7.5 mm is outside the maxilla and inside the middle meatus.
            path=route_data(data['bilateralOpenAirAndAntra'][side]['antralCenterToNaturalOstiumToNasalExterior'])[:8]
            by_region[side+'-antral-ostium']=run(path,.0047,.0040)
        if scope in ('whole','airway'):
            rs=route_data(data['bilateralOpenAirAndAntra'][side]['septalNaturalAnteriorToPosteriorExit'])
            path=[(rs[0][0],.023,min(grid.origin[2]+grid.pitch[2]*(grid.size[2]-1),.047)),*rs[1:-1],
                  (rs[-1][0],.019,max(grid.origin[2],-.023))]
            by_region[side+'-septal-airway']=run(path,.0052,.0053)
        if scope=='whole':
            lines=data['bilateralOrbitalCavities'][side]['anteriorOrbitalExit']
            by_region[side+'-orbital-rim']=run(route_data(lines)[:-1],.0065,.0058)
    if scope.startswith('canal-'):
        proof=json.loads((native.parent/'native-cuff-registration.json').read_bytes())
        centers=[r['wholeActualCanal']['centroidM'] for r in proof['planeMeasurements']]
        by_region[scope+'-bony-interface']=run(centers,.0025,.0020)
    a.native.save(native.parent/'native-signed-14-edge-proof.json',dict(source=a.pin(leaf),field=a.pin(field),
         resolution=grid.size,routeChecks=by_region,scope=scope,
         interpretation='Raw native positive distances, native 14-edge neighborhood and independent exact triangle veto. A registered dissection collar is a tissue-occupied bony interface.'))
    print(scope,{k:(len(v['segments']),len(v['missing'])) for k,v in by_region.items()},flush=True)

if __name__=='__main__':proofs(sys.argv[1])
