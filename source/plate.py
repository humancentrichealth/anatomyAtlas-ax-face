# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Actual registered anatomical contours in one teaching projection."""
import html
import json
import math

import author as a

def write():
    raw=a.RUN/'whole/raw'
    data=json.loads((raw/'anatomical-physical-controls.json').read_bytes())
    primary=a.surface.mesh_surface(raw/'export/profile-assembly.10d')
    plane=[0.,0.,1.,-.022]
    result=a.surface.cut_contours(primary,plane)
    canvas=['<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="770" viewBox="0 0 1200 770">',
      '<title>Registered facial anatomical sections and jaw landmarks</title>',
      '<desc>Physical native mesh intersections in millimetres, with patient right and left from the anterior.</desc>',
      '<rect width="1200" height="770" fill="#f5f1e8"/>',
      '<g font-family="system-ui, sans-serif" fill="#273237">',
      '<text x="58" y="55" font-size="27" font-weight="700">Viscerocranium</text>',
      '<text x="58" y="87" font-size="15">Physical native contours and landmark projections · millimetres</text>',
      '<text x="62" y="145" font-size="18" font-weight="600">Coronal morphology at Z +22</text>',
      '<text x="652" y="145" font-size="18" font-weight="600">Left ramus and mandibular canal</text>']
    def poly(points,col,fill='none',w=2,dash=''):
        xy=' '.join(f'{x:.2f},{y:.2f}' for x,y in points)
        canvas.append(f'<polyline points="{xy}" fill="{fill}" stroke="{col}" stroke-width="{w}" stroke-linejoin="round" {dash}/>')
    # True degree-2 native loops.
    for l in result['loops']:
        p=l['sectionCoordinates']
        pts=[(323+x*4500,550-y*4500) for x,y in p]
        poly(pts+pts[:1], '#3a728a' if l['nestingDepth']%2 else '#62554c',
             '#cfe4e8' if l['nestingDepth']%2 else 'none',1.9)
    for label,item in [('Right orbit',[-.031,.044]),('Left orbit',[.031,.044]),
                       ('Right antrum',[-.025,.019]),('Left antrum',[.025,.019])]:
        x,y=323+item[0]*4500,550-item[1]*4500
        canvas.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="middle" font-size="13">{label}</text>')
    canvas.append('<path d="M65 552 h90" stroke="#3e4d4d" stroke-width="2"/>')
    canvas.append('<text x="110" y="572" text-anchor="middle" font-size="12">20 mm</text>')
    jaw=a.surface.mesh_surface(raw/'export/components/mandible.10d')
    cuts=a.surface.cut_contours(jaw,[1.,0.,0.,-.048])
    scale=5700
    draw=lambda y,z:(916+z*scale,365-y*scale)
    for l in cuts['loops']:
        p=l['sectionCoordinates']
        pts=[draw(y,z) for y,z in p]
        poly(pts+pts[:1],'#645349','#eadccd' if l['nestingDepth']%2==0 else '#f5f1e8',1.8)
    track=data['bilateralMandibularCanal']['left']['mandibularCanal']
    coords=[q['fromM'] for q in track]+[track[-1]['toM']]
    poly([draw(y,z) for _,y,z in coords],'#a8503a',w=4)
    for label,item,offset in [('Condylar process','condylarProcess',(-17,-25)),
                              ('Mandibular notch','mandibularNotch',(8,30)),
                              ('Coronoid process','coronoidProcess',(15,-32))]:
        _,y,z=data['bilateralMandibularSuperiority']['left'][item]['pointM']
        x,y=draw(y,z)
        dx,dy=offset
        canvas.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3" fill="#303839"/>')
        canvas.append(f'<path d="M{x:.2f} {y:.2f} l{dx} {dy}" stroke="#303839" stroke-width="1"/>')
        canvas.append(f'<text x="{x+dx:.1f}" y="{y+dy-5:.1f}" font-size="13">{label}</text>')
    for label,key in [('Mandibular foramen','entryCenterM'),('Mental foramen','exitCenterM')]:
        _,y,z=data['bilateralMandibularCanal']['left'][key]
        x,y=draw(y,z)
        canvas.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4" fill="#a8503a"/>')
        canvas.append(f'<text x="{x:.1f}" y="{y+22:.1f}" text-anchor="middle" font-size="13">{label}</text>')
    canvas.append('<text x="649" y="700" font-size="13">Jaw section at X +48, with the actual canal projected from its changing depth.</text>')
    canvas.append('<text x="59" y="726" font-size="12">Copyright © 2026 Timothy Charles Holborn · CC BY-NC-ND 4.0</text></g></svg>')
    (raw/'registered-facial-landmarks.svg').write_text('\n'.join(canvas),encoding='utf-8')
if __name__=='__main__':write()
