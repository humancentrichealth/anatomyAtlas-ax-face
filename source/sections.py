# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Canonical section definitions and exact registered native canal cuffs."""
import json
import math
import sys

import author as a

PLANES={
 'coronal-orbits-maxillary-sinuses-turbinates':[0.,0.,1.,-.022],
 'axial-zygomatic-maxillary-mandibular-arch':[0.,1.,0.,.035],
 'midsagittal-nasal-septum-hard-palate':[1.,0.,0.,0.],
}
SELECTED={
 'antral-left':('parasagittal-left-maxillary-antrum-registered-companion',[1.,0.,0.,-.024201857]),
 'antral-right':('parasagittal-right-maxillary-antrum-registered-companion',[1.,0.,0.,.024201857]),
 'airway':('midsagittal-nasal-septum-hard-palate',[1.,0.,0.,0.]),
 'airway-left':('coronal-left-native-nasal-mucoperiosteal-context',[0.,0.,1.,-.023]),
 'airway-right':('coronal-right-native-nasal-mucoperiosteal-context',[0.,0.,1.,-.02362]),
 'canal-left':('coronal-left-mandibular-canal-dissection-registered-companion',[0.,0.,1.,.0027]),
 'canal-right':('coronal-right-mandibular-canal-dissection-registered-companion',[0.,0.,1.,.0027]),
 'intact-left':('coronal-left-mandibular-intact-neurovascular-tissue',[0.,0.,1.,.0027]),
 'intact-right':('coronal-right-mandibular-intact-neurovascular-tissue',[0.,0.,1.,.0027]),
}

def cuff(scope):
    left=scope.endswith('left')
    intact=scope.startswith('intact')
    side=1 if left else -1
    whole=a.RUN/'whole/raw/export/components'
    source=whole/'mandible.10d'
    occupant=whole/(('left-' if left else 'right-')+'inferior-alveolar-neurovascular-bundle.10d')
    physical=a.surface.mesh_surface(source)
    nerve=a.surface.mesh_surface(occupant)
    named=a.CAVITIES['canal']
    rows=a.header()
    outer=[];inner=[];bundle=[];measures=[]
    count=48
    for dp in (-.0022,-.00135,-.00057,0.,.00064,.0014,.0022):
        form=[0.,0.,1.,.0027+dp]
        raw=a.surface.cut_contours(physical,form)
        holes=sorted([c for c in raw['loops'] if c['nestingDepth']%2 and c['centroidM'][0]*side>0],key=lambda c:-c['areaMm2'])
        assert holes and not raw['openVertices'],(form,holes,raw['openVertices'])
        hole=holes[0]
        origin=tuple(hole['centroidM'][:2])
        bone=min((c for c in raw['loops'] if c['nestingDepth']%2==0 and a.gold.polygon_inside(c['sectionCoordinates'],origin)),
                 key=lambda c:c['areaMm2'])
        tissue=a.surface.cut_contours(nerve,form)['loops'][0]
        tissue_origin=tuple(tissue['centroidM'][:2])
        R,W,T=[],[],[]
        margins=[]
        for i in range(count):
            t=math.tau*(i+.101)/count
            h=a.gold.radial(origin,hole['sectionCoordinates'],t)
            complete=a.gold.radial(origin,bone['sectionCoordinates'],t)
            q=a.gold.radial(tissue_origin,tissue['sectionCoordinates'],t)
            reserve=complete-h
            assert reserve>.00085,(scope,dp,i,reserve)
            r=h+min(.0016,reserve*.75)
            xy=(math.cos(t),math.sin(t))
            R.append(tuple((origin[i]+h*xy[i])*1000 for i in range(2))+(-form[3]*1000,))
            W.append(tuple((origin[i]+r*xy[i])*1000 for i in range(2))+(-form[3]*1000,))
            T.append(tuple((tissue_origin[i]+q*xy[i])*1000 for i in range(2))+(-form[3]*1000,))
            margins.append(reserve)
        inner.append(R);outer.append(W);bundle.append(T)
        measures.append(dict(planeAbcd=form,wholeActualCanal=hole,wholeActualBone=bone,intactBundle=tissue,
                             minimumRemainingCortexM=min(margins)))
    # Descending Z and the chart angular basis XY produce outward winding.
    rings=[*outer,*reversed(inner),outer[0]]
    coords=json.dumps([[[round(x*.001,10) for x in p] for p in ring] for ring in rings],separators=(',',':'))
    rows.append(a.native.invoke('trim','manifold.loft',f'{{sections:{coords},caps:false,interpolation:"linear"}}'))
    rows.append(a.native.invoke('bone','manifold.realize_instances','{instances:{prototype:trim,points:[[0,0,0]]}}'))
    assembly=[('cortical-canal-cuff','bone')]
    if intact:
        rows.append(a.loft('bundle',bundle[::-1]))
        assembly.append(('intact-neurovascular-bundle','bundle'))
    a.assemble(rows,assembly)
    classification=a.NEUTRAL if intact else named
    entity=a.ASSET+'#same-frame-'+scope+'-inferior-alveolar-native-cuff'
    rows.append(a.native.invoke('sealed','manifold.seal_sdf_brick_10d',
        f'{{mesh:joined.mesh,entity_iri:"{entity}",wall_iri:"{a.WALL}",lumen_iri:"{classification}",resolution:48,padding:0.003,narrow_band_voxels:4.0}}'))
    out=a.RUN/scope/'field'
    a.native.execute_vibe(out,a.native.source(rows,{'section-source.10d':'sealed.asset',scope+'.sdfb':'sealed.field'}),'registered-cuff.hmc')
    a.native.save(out/'native-cuff-registration.json',dict(wholeBone=a.pin(source),wholeIntactBundle=a.pin(occupant),
         nativeSource=a.pin(out/'export/section-source.10d'),nativeField=a.pin(out/'export'/(scope+'.sdfb')),
         planeMeasurements=measures,dMin=0,dMax=1,
         compartmentOccupancy='tissue-occupied-dissection-interface',
         method='Seven registered physical contours, independently metered against primary native bone and bundle. A local collar of actual bone terminates at explicit specimen trims.'))
    a.screen(out/'export'/'section-source.10d')

def antral_cuff(scope):
    side=1 if '-left' in scope else -1
    bind='left' if side==1 else 'right'
    whole=a.RUN/'whole/raw/export/components'/f'{bind}-maxilla.10d'
    physical=a.surface.mesh_surface(whole)
    outer=[];inner=[];measurements=[]
    for dz in (-.0019,-.00117,-.00054,0,.00061,.00123,.0019):
        plane=[0.,0.,1.,-.022+dz]
        cuts=a.surface.cut_contours(physical,plane)
        assert not cuts['openVertices'] and len(cuts['loops'])==2,cuts
        body,hole=sorted(cuts['loops'],key=lambda q:q['nestingDepth'])
        origin=tuple(hole['centroidM'][:2])
        loops=[[],[]]
        for i in range(64):
            t=math.tau*(i+.13)/64
            for j,item in enumerate((body,hole)):
                r=a.gold.radial(origin,item['sectionCoordinates'],t)
                loops[j].append((1000*(origin[0]+r*math.cos(t)),1000*(origin[1]+r*math.sin(t)),-1000*plane[3]))
        outer.append(loops[0])
        inner.append(loops[1])
        measurements.append(dict(planeAbcd=plane,fullContour=hole,fullWall=body))
    rings=[*outer,*reversed(inner),outer[0]]
    coords=json.dumps([[[round(x*.001,10) for x in p] for p in ring] for ring in rings],separators=(',',':'))
    rows=a.header()
    rows.append(a.native.invoke('trim','manifold.loft',f'{{sections:{coords},caps:false,interpolation:"linear"}}'))
    rows.append(a.native.invoke('bone','manifold.realize_instances','{instances:{prototype:trim,points:[[0,0,0]]}}'))
    entity=a.ASSET+'#same-frame-'+scope+'-native-cuff'
    refined=scope.endswith('-fine')
    if refined:
        domain=[[round(min(t[i] for ring in rings for t in ring)*.001-.0008,8) for i in range(3)],
                [round(max(t[i] for ring in rings for t in ring)*.001+.0008,8) for i in range(3)]]
        extra=',refinement_bounds:'+json.dumps(domain,separators=(',',':'))
    else:
        extra=''
    rows.append(a.native.invoke('sealed','manifold.seal_sdf_brick_10d',
        f'{{mesh:bone,entity_iri:"{entity}",wall_iri:"{a.WALL}",lumen_iri:"{a.CAVITIES["antral"]}",resolution:48,padding:0.003,narrow_band_voxels:4.0{extra}}}'))
    out=a.RUN/scope/'field'
    a.native.execute_vibe(out,a.native.source(rows,{'section-source.10d':'sealed.asset',scope+'.sdfb':'sealed.field'}),'registered-cuff.hmc')
    a.native.save(out/'native-cuff-registration.json',dict(wholeBone=a.pin(whole),nativeSource=a.pin(out/'export/section-source.10d'),
        nativeField=a.pin(out/'export'/(scope+'.sdfb')),planeMeasurements=measurements,
        method='Seven same-frame measured primary wall and lumen contours. The exterior crop opens anatomically empty cross-section cuffs without adding material to the native full bone.'))
    a.screen(out/'export'/'section-source.10d')


def field_root(scope):
    stored='antral' if scope in ('antral-left','antral-right') else scope
    folder=a.RUN/stored/('field-refined' if stored in ('airway-left','airway-right') else 'field')
    if stored in ('airway','antral') and not folder.exists():folder=a.HERE/'attempt-e'/stored/'field'
    return folder,stored

def emit(which):
    sources=[]; specs=[]
    if which=='all':
        specs.extend(('whole','diagnostics',name,form) for name,form in PLANES.items())
    scopes=set(sys.argv[2:]) if len(sys.argv)>2 else set(SELECTED)
    specs.extend((scope,'sections',name,form) for scope,(name,form) in SELECTED.items() if scope in scopes)
    rows=a.header(); outputs={}
    for i,(scope,category,name,form) in enumerate(specs):
        token='source_'+str(i)
        source=field_root(scope)[0]/'export/section-source.10d'
        assert source.exists(),source
        sources.append((token,'10d',source))
        rows.append(a.native.invoke('slice_'+str(i),'manifold.configure_interactive_cutaway',f'{{source:"{token}",plane_abcd:{json.dumps(form)}}}'))
        outputs[f'{category}/{name}.json']='slice_'+str(i)+'.descriptor'
    root=a.RUN/('native-sections-final' if which=='all' else 'trial-'+__import__('hashlib').sha256('|'.join(sorted(scopes)).encode()).hexdigest()[:10])
    a.native.execute_vibe(root,a.native.source(rows,outputs),'descriptors.hmc',sources)
    for key in outputs:
        d=json.loads((root/'export'/key).read_bytes())
        print(key,'wall',d['cut_wall_triangles'],'raw',d['lumen_triangles'],flush=True)

if __name__=='__main__':
    if sys.argv[1]=='cuff':cuff(sys.argv[2])
    elif sys.argv[1]=='antral':antral_cuff(sys.argv[2])
    else:emit(sys.argv[1])
