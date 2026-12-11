# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Registered nasal respiratory-mucoperiosteal context.

Four longitudinal surface regions follow the septum, hard palate, conchal
lateral wall and anterior ethmoidal roof. The piriform and choanal ends stay
open. Shared native trim panels preserve the paired middle-meatal ostia.
"""
import math
import json

from profiles import smooth_frames
from jaw import mean

SHAPE=[
 (-18,9.7,34.3,1.9,8.4,1.00),
 (-12,8.5,40.4,1.9,9.0,1.02),
 (-4,7.85,44.1,1.85,9.2,1.03),
 (5,7.7,46.0,1.9,9.35,1.02),
 (10.7,7.7,47.0,1.9,9.35,1.00),
 (12.0,7.7,47.5,1.9,9.4,1.00),
 (15.0,7.65,47.7,1.9,9.42,1.00),
 (16.2,7.65,47.8,1.9,9.42,1.00),
 (22,7.65,47.0,1.83,9.65,1.00),
 (27,7.7,44.5,1.82,9.75,1.00),
 (32,8.2,40.1,1.77,9.65,.98),
 (37,10.0,34.7,1.72,8.95,.92),
 (41.5,12.0,30.5,1.70,8.3,.89),
 (45.2,14.6,28.3,1.75,7.85,.88)
]
# normalized fraction of height; x mixes the two lateral borders by xU.
# Concavity along y = 13 to 20 mm preserves the native inferior conchal scroll.
BOUNDARY=[
    (.00,.035),(.15,.00),(.41,.00),(.70,.023),(.92,.061),(1.00,.108),
    (.83,.15),(.60,.175),(.51,.215),(.50,.259),(.66,.3),(.86,.36),
    (.91,.42),(.92,.48),(.89,.54),(.82,.61),(.72,.69),(.67,.77),
    (.60,.842),(.52,.91),(.42,.968),(.28,1.0),(.13,.983),
    (.023,.93),(.00,.82),(.00,.68),(.02,.55),(.037,.42),(.025,.30),
    (.012,.20),(.00,.116)
]
MUCOSA_PARTS=('left-nasal-mucoperiosteal-context','right-nasal-mucoperiosteal-context')

def radial_polygon(center,direction,points):
    distances=[]
    for a,b in zip(points,points[1:]+points[:1]):
        u=(b[0]-a[0],b[1]-a[1]);v=(a[0]-center[0],a[1]-center[1])
        w=direction[0]*u[1]-direction[1]*u[0]
        if abs(w)<1e-10:continue
        ray=(v[0]*u[1]-v[1]*u[0])/w
        along=(v[0]*direction[1]-v[1]*direction[0])/w
        if ray>0 and -1e-8<=along<=1+1e-8:distances.append(ray)
    return min(distances)

def nasal_layers(side,fit=None,thick=False):
    states=list(smooth_frames(SHAPE,4))
    sides=52
    angles=[math.tau*(j+.13)/sides for j in range(sides)]
    directions=[(math.cos(t),math.sin(t)) for t in angles]
    ceiling=[]
    limiting=[]
    for z,lo,hi,x0,x1,clearance in states:
        pts=[]
        center=(4.55,23.)
        for j,(v,h) in enumerate(BOUNDARY):
            x=x0+(x1-x0)*v
            y=lo+(hi-lo)*h
            if y>35 and v>.15:x-=max(0,y-35)*v*.098
            pts.append((x,y))
        layer=[]
        bounds=[]
        for dx,dy in directions:
            intended=radial_polygon(center,(dx,dy),pts)
            if fit:
                A=(side*center[0]*.001,center[1]*.001,z*.001)
                B=(side*(center[0]+dx*intended)*.001,(center[1]+dy*intended)*.001,z*.001)
                hits=fit.along(A,B)
                actual=intended*hits[0] if hits else None
            else:
                actual=None
            radius=intended if actual is None else min(intended,actual-.43)
            assert radius>1.15,(side,z,dx,dy,radius)
            layer.append(radius)
            bounds.append(dict(intendedMm=intended,projectedCortexMm=actual))
        limiting.append(bounds)
        ceiling.append(layer)
    outer=[];inner=[]
    for i,((z,*_),bounds) in enumerate(zip(states,ceiling)):
        radii=[]
        for j in range(sides):
            local=[ceiling[k][(j+m)%sides]+.22*abs(k-i)+.20*abs(m)
                   for k in range(max(0,i-2),min(len(states),i+3)) for m in range(-2,3)]
            radii.append(min(bounds[j],min(local)))
        O=[];I=[]
        xy=[(dx*r,dy*r) for (dx,dy),r in zip(directions,radii)]
        if thick:
            edges=list(zip(xy,xy[1:]+xy[:1]))
            def bore_distance(x,y):
                d=math.inf
                for (ax,ay),(bx,by) in edges:
                    px,py=bx-ax,by-ay
                    v=((x-ax)*px+(y-ay)*py)/(px*px+py*py)
                    v=min(1.,max(0.,v))
                    d=min(d,math.hypot(x-ax-v*px,y-ay-v*py))
                return d
            target=min(1.05,bore_distance(0.,0.)*.62)
        for j,((dx,dy),radius) in enumerate(zip(directions,radii)):
            inner_radius=radius-(.86 if abs(dy)>.78 else .73)*radius/(radius+.43)
            if thick:
                low=0.
                high=radius
                for _ in range(17):
                    t=(low+high)/2
                    if bore_distance(dx*t,dy*t)>=target:low=t
                    else:high=t
                inner_radius=low
            O.append((side*(4.55+dx*radius),23+dy*radius,z))
            I.append((side*(4.55+dx*inner_radius),23+dy*inner_radius,z))
        outer.append(O[::-1] if side==1 else O)
        inner.append(I[::-1] if side==1 else I)
    return outer,inner,states,limiting

def shell(side,fit=None,thick=False):
    outer,inner,states,limiting=nasal_layers(side,fit,thick)
    count=len(outer[0])
    # Native middle meatal opening directed above the inferior turbinate.
    k0=min(range(len(states)),key=lambda i:abs(states[i][0]-10.7))
    k1=min(range(len(states)),key=lambda i:abs(states[i][0]-16.2))
    left,right=7,12
    if side==1:left,right=count-1-right,count-1-left
    triangles=[]
    def panel(a,b,c,d,flip=False):
        triangles.extend([(a,c,b),(a,d,c)] if flip else [(a,b,c),(a,c,d)])
    for layer,flip in [(outer,False),(inner,True)]:
        for k,(a,b) in enumerate(zip(layer,layer[1:])):
            for j in range(count):
                if k0<=k<k1 and left<=j<right:continue
                h=(j+1)%count
                panel(a[j],b[j],b[h],a[h],flip)
    def perimeter(l):
        return [*(l[k0][j] for j in range(right,left,-1)),
                *(l[k][left] for k in range(k0,k1)),
                *(l[k1][j] for j in range(left,right)),
                *(l[k][right] for k in range(k1,k0,-1))]
    O,I=perimeter(outer),perimeter(inner)
    for k in range(len(O)):
        j=(k+1)%len(O)
        panel(O[k],O[j],I[j],I[k])
    for j in range(count):
        k=(j+1)%count
        panel(outer[0][j],outer[0][k],inner[0][k],inner[0][j])
        panel(outer[-1][k],outer[-1][j],inner[-1][j],inner[-1][k])
    return triangles,dict(inlet=inner[-1],choana=inner[0],middleMeatusOutlines=[I,O],planes=states,registeredAnatomyProjection=limiting)

def native_panels(rows,invoke,tag,triangles):
    handles=[]
    for i in range(0,len(triangles),580):
        rs=[[],[]]
        for a,b,c in triangles[i:i+580]:
            rs[0].extend([a,a,c,a,a])
            rs[1].extend([a,b,c,a,a])
        k=f'{tag}_panel_{i}'
        data=json.dumps([[[round(x*.001,10) for x in p] for p in t] for t in rs],separators=(',',':'))
        rows.append(invoke(k,'manifold.loft',f'{{sections:{data},caps:false,interpolation:"linear"}}'))
        rows.append(invoke(k+'_weld','manifold.realize_instances',f'{{instances:{{prototype:{k},points:[[0,0,0]]}}}}'))
        handles.append(k+'_weld')
    items=','.join(f'{{key:"{k}",mesh:{k},shading:"flat"}}' for k in handles)
    rows.append(invoke(tag+'_assembly','manifold.sweep_assembly_profile','{title:"Registered nasal mucoperiosteum",parts:['+items+']}'))
    rows.append(invoke(tag,'manifold.realize_instances',f'{{instances:{{prototype:{tag}_assembly.mesh,points:[[0,0,0]]}}}}'))
    return tag

def standalone(side,scope,thick=False):
    import author as a
    R=a.HERE/('mucosa-test-'+scope)
    r=a.header();v='mucosa_native'
    original=a.RUN/'whole/raw/export/profile-assembly.10d'
    model=a.prior.SurfaceIntersections(a.surface.mesh_surface(original))
    mesh,profile=shell(side,model,thick)
    profile['bonyLandmarkSource']=a.pin(original)
    native_panels(r,a.native.invoke,v,mesh)
    r.append(a.native.invoke('part','manifold.compile_10d',f'{{mesh:{v},entity_iri:"{a.ASSET}#{scope}-mucoperiosteal-context"}}'))
    a.native.execute_vibe(R,a.native.source(r,{'mucosa-native.10d':'part'}),'mucosa.hmc')
    a.screen(R/'export/mucosa-native.10d')
    a.native.save(R/'native-mucosa-profile.json',profile)

def bake(side,refined=False,thick=False):
    import author as a
    label='left' if side==1 else 'right'
    named='airway-'+label
    version='d' if thick else 'c'
    original=a.HERE/('mucosa-test-'+label+'-'+version)/'export/mucosa-native.10d'
    if not original.exists():standalone(side,label+'-'+version,thick)
    rest=a.RUN/'whole/raw/export/profile-assembly.10d'
    v,f=a.native.decode_geometry(rest); w,g=a.native.decode_geometry(original)
    vertices=v+w
    faces=f+[tuple(len(v)+i for i in t) for t in g]
    real=a.native.intersection_screen((vertices,faces))
    assert not real['properNonAdjacentCrossings'],real['properNonAdjacentCrossings'][:20]
    dest=a.RUN/named/('field-thick' if thick else ('field-refined' if refined else 'field'))
    dest.mkdir(parents=True,exist_ok=True)
    a.native.save(dest/'registered-mucoperiosteal-geometry.json',dict(
        anatomicalBase=a.pin(rest),sameCoordinateContext=a.pin(original),properCrossingCount=0,
        candidatePairs=real['testedAabbOverlaps'],
        continuity='Entire unilateral nasal mucoperiosteal region with conchal meatal relief, registered palatal and septal surfaces and superior ethmoidal region. The piriform and choanal openings and middle-meatal ostium are modeled independently.'))
    r=a.header()
    anchor=[[(0,0,0),(.004,0,0),(.004,0,.004),(0,0,.004)],
            [(0,.004,0),(.004,.004,0),(.004,.004,.004),(0,.004,.004)]]
    rr=a.ASSET+'#registered-mucoperiosteal-reader'
    if refined:
        X=[min(q[0] for q in w)-.0009,max(q[0] for q in w)+.0009]
        Y=[min(q[1] for q in w)-.0009,max(q[1] for q in w)+.0009]
        extra=',refinement_bounds:'+json.dumps([[X[0],Y[0],.020],[X[1],Y[1],.026]],separators=(',',':'))
    else:
        extra=''
    r.extend([a.native.loft('anchor',anchor,caps=True,samples=2),
              a.native.invoke('anchor_asset','manifold.compile_10d',f'{{mesh:anchor,entity_iri:"{rr}"}}'),
              a.native.invoke('rig','kinetics.compile_skl2_rig',f'{{source:anchor_asset,joints:[{{iri:"{rr}",swing_twist_rad:[0,0,0,0]}}]}}'),
              a.native.invoke('context','kinetics.bind_skin_and_morphs',f'{{source:"registered-mucosa",rig:rig.rig,binds:[{{iri:"{rr}",world_position_m:[0,0,0],world_rotor_wxyz:[1,0,0,0]}}],actor_group_iri:"{rr}",context_iri:"{a.ASSET}",method:"envelope",falloff_m:0.08}}'),
              a.native.invoke('sealed','manifold.seal_sdf_brick_10d',f'{{mesh:context.mesh,entity_iri:"{a.ASSET}#{named}-mucoperiosteal-state",wall_iri:"{a.WALL}",lumen_iri:"{a.CAVITIES["airway"]}",resolution:48,padding:0.003,narrow_band_voxels:4.0{extra}}}')])
    a.native.execute_vibe(dest,a.native.source(r,{'section-source.10d':'sealed.asset',named+'.sdfb':'sealed.field'}),
        'registered-airway-context.hmc',[('registered-mucosa','10d',original)])
    a.native.save(dest/'registered-mucosa-sampling.json',dict(rest=a.pin(rest),nativeSource=a.pin(dest/'export/section-source.10d'),
        nativeField=a.pin(dest/'export'/(named+'.sdfb')),context=a.pin(original)))

if __name__=='__main__':
    import sys
    side=-1 if 'right' in sys.argv else 1
    if 'bake' in sys.argv:bake(side,'fine' in sys.argv,'thick' in sys.argv)
    else:standalone(side,('left' if side==1 else 'right')+('-d' if 'thick' in sys.argv else '-c'),'thick' in sys.argv)
