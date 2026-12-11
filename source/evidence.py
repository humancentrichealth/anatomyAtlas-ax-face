# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Exact bilateral physical and registered field verification."""
import json
import math
import sys

import author as a
import jaw

def mm(p):return tuple(x*.001 for x in p)
def dot(v,w):return sum(x*y for x,y in zip(v,w))

def mesh_tests():
    root=a.RUN/'whole/raw'
    primary=root/'export/profile-assembly.10d'
    faces=a.surface.mesh_surface(primary)
    whole=a.prior.SurfaceIntersections(faces)
    components={}
    for path in sorted((root/'export/components').glob('*.10d')):
        stat=a.native.inspect_leaf(path)
        assert not any(stat[k] for k in ('boundaryEdges','nonmanifoldEdges','unbalancedEdges','degenerateFaces')),path
        assert all(c['signedSixVolumeQuantized']>0 for c in stat['shells']),path
        points,t=a.native.decode_geometry(path)
        components[path.stem]=dict(source=a.pin(path),triangles=len(t),boundsM=[
            [min(p[i] for p in points) for i in range(3)],[max(p[i] for p in points) for i in range(3)]])
    assert all(x in components for x in a.PARTS)
    stats=json.loads((root/'geometry-screen.json').read_bytes())
    assert not stats['intersection']['properNonAdjacentCrossings'],stats['intersection']['properNonAdjacentCrossings'][:10]
    routes={}
    orbit={}
    ports={}
    osteal=a.prior.SurfaceIntersections(a.surface.mesh_surface(root/'export/components/mandible.10d'))
    def measure_line(wall,pts):
        return [dict(fromM=A,toM=B,properIntersections=wall.along(A,B)) for A,B in zip(pts,pts[1:])]
    def checked(wall,pts):
        data=measure_line(wall,pts)
        errors=[e for e in data if e['properIntersections']]
        assert not errors,errors
        return data
    def centre(r):
        return tuple(sum(p[i] for p in r)/len(r) for i in range(3))
    for side,label in ((1,'left'),(-1,'right')):
        ra=[(side*x,y,z) for x,y,z in [(25,19.5,22),(20,19.8,23),(16,21.3,22),
             (13,23.7,19.6),(11.5,26.8,17),(10.4,29.9,15.0),(9.65,30.1,14.5),(7.5,30.1,13.2),
             (5.2,28,15),(5.0,24,30),(5.1,23,43),(5.1,23,52)]]
        rn=[(side*x,y,z) for x,y,z in [(5.1,23,52),(5.1,23,38),(4.8,23,30),
            (4.8,23,19),(4.8,23,5),(4.8,22,-9),(4.8,20,-20),(4.8,18,-34)]]
        orb=[(side*x,y,z) for x,y,z in [(29,43,5),(30,43,15),(31,43,27),(32,43,40),(32,43,51)]]
        routes[label]=dict(antralCenterToNaturalOstiumToNasalExterior=checked(whole,[mm(q) for q in ra]),
               septalNaturalAnteriorToPosteriorExit=checked(whole,[mm(q) for q in rn]))
        orbit[label]=dict(anteriorOrbitalExit=checked(whole,[mm(q) for q in orb]))
        orbital_plane=[0.,0.,1.,-.0232]
        label_probe=mm((29*side,43,23.2))
        for bone,pt,other in [('orbitalFloor',label_probe,mm((29*side,13,23.2))),
            ('superiorFrontalRim',label_probe,mm((24*side,61,23.2))),
            ('inferiorConcha',mm((4*side,16,19)),mm((8.8*side,16,19))),
            ('hardPalate',mm((6*side,9,22)),mm((6*side,0,22)))]:
            test=whole.along(pt,other)
            orbit[label][bone]=dict(fromM=pt,toM=other,intersections=test)
        anatomy=json.loads((root/'mandibular-native-profile.json').read_bytes())[label]
        ary=anatomy['crossSectionsMm']
        centreline=[mm(centre(r)) for r in ary]
        # The boundary centroid need not lie exactly on a curved aperture.
        # Prove clearance by overextending along the last two stations.
        dx=tuple(y-x for x,y in zip(centreline[1],centreline[0]))
        a0=tuple(x+3*t for x,t in zip(centreline[0],dx))
        e1=centreline[-1]
        dx=tuple(y-x for x,y in zip(centreline[-2],e1))
        a1=tuple(x+4*t for x,t in zip(e1,dx))
        checks=checked(osteal,[a0,*centreline[1:-1],a1])
        ports[label]=dict(mandibularCanal=checks,anteroposteriorLengthM=sum(math.dist(a,b) for a,b in zip(centreline,centreline[1:])),
                         mandibularForamenPerimeterM=[mm(p) for p in ary[0]],mentalForamenPerimeterM=[mm(p) for p in ary[-1]],
                         entryCenterM=centreline[0],exitCenterM=centreline[-1],
                         nativeIntactTissue=components[label+'-inferior-alveolar-neurovascular-bundle']['source'])
    projected={}
    for side,label in ((1,'left'),(-1,'right')):
        profile=[]
        for z in range(-50,-20):
            positions=[]
            for x in [i*.5 for i in range(84,121)]:
                point=(side*.001*x,.014,z*.001)
                ray=osteal.along(point,(point[0],-.035,point[2]))
                if ray:positions.append((.014-.049*ray[0],point[0]))
            if positions:
                y,x=max(positions)
                profile.append(dict(pointM=[x,y,z*.001],projection='ray from +Y'))
        condyle=max((r for r in profile if r['pointM'][2]<-.040),key=lambda r:r['pointM'][1])
        notch=min((r for r in profile if -.037<=r['pointM'][2]<=-.032),key=lambda r:r['pointM'][1])
        coronoid=max((r for r in profile if -.032<r['pointM'][2]<-.025),key=lambda r:r['pointM'][1])
        dy=min(condyle['pointM'][1],coronoid['pointM'][1])-notch['pointM'][1]
        assert dy>.003,(label,condyle,notch,coronoid)
        x,y,z=condyle['pointM']
        contextual=a.prior.SurfaceIntersections(a.surface.mesh_surface(root/'export/components'/(label+'-temporal-mandibular-fossa-context.10d')))
        ceiling=contextual.along((x,y,z),(x,y+.012,z))
        assert ceiling and .0004<ceiling[0]*.012<.008,(label,condyle,ceiling)
        projected[label]=dict(condylarProcess=condyle,mandibularNotch=notch,coronoidProcess=coronoid,
            minimumProcessToNotchReliefM=dy,actualOpposingFossaClearanceM=ceiling[0]*.012,
            nativeSuperiorEnvelope=profile)
    a.native.save(root/'anatomical-physical-controls.json',dict(source=a.pin(primary),
        chart='positive X subject left, positive Y superior, positive Z anterior, metres',parts=components,
        fourteenBoneIds=a.PARTS,bilateralMandibularSuperiority=projected,bilateralOpenAirAndAntra=routes,bilateralOrbitalCavities=orbit,
        bilateralMandibularCanal=ports,tissueOccupancy='tissue-occupied-dissection-interface',
        meaning='A dry bony teaching preparation exposes orbital and nasal rims. Intact inferior alveolar nerve/vessel-bundle contours occupy their bony canals in the primary.'))

if __name__=='__main__':mesh_tests()
