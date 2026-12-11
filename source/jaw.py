# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native ruled surfaces with four physically welded mandibular ostial rims.

The input jaw wall is the same stationed anatomical sweep before and after the
drilling experiment. Shared perimeter samples replace only the omitted panels.
"""
import math
import json
from pathlib import Path

import profiles as p

def dot(a,b):return sum(x*y for x,y in zip(a,b))

def mean(points):
    return tuple(sum(q[i] for q in points)/len(points) for i in range(3))

def perimeter(rings,k0,k1,j0,j1):
    # Boundary orientation matches the surviving outer panel. A canal uses
    # reverse directed edge at its entrance and the same directed edge at exit.
    m=len(rings[0])
    keys=[*( (k0,j) for j in range(j0,j1) ),
          *( (k,j1) for k in range(k0,k1) ),
          *( (k1,j) for j in range(j1,j0,-1) ),
          *( (k,j0) for k in range(k1,k0,-1) )]
    return [rings[k][j%m] for k,j in keys]

def ports(side):
    if side==1:return ((13,15,25,29),(28,30,44,48))
    return ((57,59,25,29),(42,44,44,48))

def axial_frame(t):
    u=p.unit(p.cross((0,1,0),t))
    return u,p.cross(t,u)

def phases(loop,center,t):
    u,v=axial_frame(t)
    return [math.atan2(dot(p.sub(q,center),v),dot(p.sub(q,center),u)) for q in loop]

def unwrap(vals):
    out=vals[:1]
    for x in vals[1:]:
        out.append(out[-1]+math.remainder(x-out[-1],math.tau))
    return out

def canal_rings(outer,side):
    raw0=perimeter(outer,*ports(side)[0])
    raw1=perimeter(outer,*ports(side)[1])[::-1]
    A=mean(raw0); B=mean(raw1)
    body=[
        (43.3*side,-22.4,-31.0,1.94,1.93),
        (47.0*side,-25.0,-26.4,2.15,2.12),
        (43.6*side,-31.3,-17.5,2.10,2.14),
        (39.8*side,-34.7,-7.0,2.16,2.08),
        (34.9*side,-36.1,3.3,2.14,2.0),
        (29.7*side,-37.05,12.6,1.82,1.76),
        (28.35*side,-37.2,16.1,1.62,1.61),
        (28.50*side,-36.85,18.55,1.54,1.53),
        ((B[0]-1.62*side),B[1]-.16,B[2]-1.76,1.53,1.56)]
    stations=[(*A,1.92,1.92),*body,(*B,1.79,1.85)]
    frames=list(p.smooth_frames(stations,4))
    tangent=lambda i:p.unit(p.sub(frames[min(i+1,len(frames)-1)][:3],frames[max(i-1,0)][:3]))
    a=unwrap(phases(raw0,A,tangent(0)))
    end_phase=phases(raw1,B,tangent(len(frames)-1))
    phase_index=min(range(len(raw1)),key=lambda i:abs(math.remainder(end_phase[i]-a[0],math.tau)))
    raw1=raw1[phase_index:]+raw1[:phase_index]
    b=unwrap(phases(raw1,B,tangent(len(frames)-1)))
    b0=a[0]+math.remainder(b[0]-a[0],math.tau)
    b=[x-b[0]+b0 for x in b]
    assert all((a[1]-a[0])*(b[j+1]-b[j])>0 for j in range(len(b)-1)),(side,a,b)
    out=[raw0]
    occupants=[]
    for i,row in enumerate(frames[1:-1],1):
        c=row[:3]
        u,v=axial_frame(tangent(i))
        t=i/(len(frames)-1)
        phase=[(1-t)*x+t*y for x,y in zip(a,b)]
        radius=.98 if i>1 and i<len(frames)-2 else .93
        radial=[p.add(p.mul(u,row[3]*math.cos(phi)*radius),p.mul(v,row[4]*math.sin(phi)*radius)) for phi in phase]
        out.append([p.add(c,d) for d in radial])
        if 2<=i<=len(frames)-3:
            scale=.74 if 3<=i<=len(frames)-4 else .38
            occupants.append([p.add(c,p.mul(d,scale)) for d in radial][::-1])
    out.append(raw1)
    return out,occupants,stations

def plan():
    outer=[list(reversed(r)) for r in p.jaw_rings()]
    local={side:canal_rings(outer,side) for side in (1,-1)}
    omitted=set()
    for side in local:
        for k0,k1,j0,j1 in ports(side):
            omitted.update((k,j%len(outer[0])) for k in range(k0,k1) for j in range(j0,j1))
    triangles=[]
    m=len(outer[0])
    for k,(a,b) in enumerate(zip(outer,outer[1:])):
        for j in range(m):
            if (k,j) not in omitted:
                l=(j+1)%m
                triangles.extend([(a[j],b[j],b[l]),(a[j],b[l],a[l])])
    a,b=outer[0],outer[-1]
    ap,bp=mean(a),mean(b)
    for i in range(m):
        j=(i+1)%m
        triangles.extend([(ap,a[i],a[j]),(bp,b[j],b[i])])
    return outer,local,triangles

def mesh_vibe(rows,invoke,fmt,transform=lambda p:p):
    outer,local,triangles=plan()
    # Native two-station loft panels. Every padded degenerate stitch is
    # discarded by realize_instances, which welds identical coordinates.
    chunks=[triangles[q:q+565] for q in range(0,len(triangles),565)]
    handles=[]
    for i,batch in enumerate(chunks):
        rs=[[],[]]
        for a,b,c in batch:
            rs[0].extend([a,a,c,a,a])
            rs[1].extend([a,b,c,a,a])
        key='jaw_panel_'+str(i)
        def loft_data(r):
            return json.dumps([[[round(x*.001,10) for x in transform(q)] for q in s] for s in r],separators=(',',':'))
        rows.append(invoke(key,'manifold.loft',f'{{sections:{loft_data(rs)},caps:false,interpolation:"linear"}}'))
        clean=key+'_weld'
        rows.append(invoke(clean,'manifold.realize_instances',f'{{instances:{{prototype:{key},points:[[0,0,0]]}}}}'))
        handles.append(clean)
    for side,(rings,_,_) in local.items():
        k='jaw_duct_left' if side==1 else 'jaw_duct_right'
        rows.append(invoke(k,'manifold.loft',f'{{sections:{loft_data(rings)},caps:false,interpolation:"linear"}}'))
        handles.append(k)
    items=','.join(f'{{key:"{k}",mesh:{k},shading:"flat"}}' for k in handles)
    rows.append(invoke('jaw_patch_assembly','manifold.sweep_assembly_profile','{title:"Native jaw trim panels",parts:['+items+']}'))
    rows.append(invoke('mandible_final','manifold.realize_instances','{instances:{prototype:jaw_patch_assembly.mesh,points:[[0,0,0]]}}'))
    return 'mandible_final'

def save_profile(path):
    outer,states,_=plan()
    data={}
    for side,(rings,_,stations) in states.items():
        data['left' if side==1 else 'right']={
            'centerStationsMm':stations,'mandibularForamenPerimeterMm':rings[0],
            'mentalForamenPerimeterMm':rings[-1],'crossSectionsMm':rings,
            'basePorts':ports(side)}
    path.write_text(json.dumps(data,indent=2),encoding='utf-8')
