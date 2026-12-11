# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Stationed native anatomical profiles, in millimetres before Vibe serialization."""
import math

TAU = 2 * math.pi

def add(a, b):return tuple(x+y for x,y in zip(a,b))
def sub(a, b):return tuple(x-y for x,y in zip(a,b))
def mul(a, f):return tuple(x*f for x in a)
def norm(a):return math.sqrt(sum(x*x for x in a))
def unit(a):return mul(a, 1/norm(a))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])

def smooth_frames(stations, samples):
    for k in range(len(stations)-1):
        P0,P1,P2,P3=[stations[max(0,min(len(stations)-1,k+i))] for i in (-1,0,1,2)]
        for j in range(samples):
            t=j/samples
            yield tuple(.5*((2*b)+(-a+c)*t+(2*a-5*b+4*c-d)*t*t+(-a+3*b-3*c+d)*t*t*t)
                        for a,b,c,d in zip(P0,P1,P2,P3))
    yield stations[-1]

def sweep(stations, up, sides=32, density=3, warp=None):
    rows=list(smooth_frames(stations,density))
    result=[]
    for k,row in enumerate(rows):
        center=row[:3]
        tang=unit(sub(rows[min(k+1,len(rows)-1)][:3],rows[max(0,k-1)][:3]))
        u=unit(cross(up,tang))
        v=cross(tang,u)
        ring=[]
        for j in range(sides):
            t=TAU*j/sides
            h,w=math.cos(t),math.sin(t)
            radial=(row[3]*h,row[4]*w)
            if warp: radial=warp(k/(len(rows)-1),t,*radial)
            ring.append(add(center,add(mul(u,radial[0]),mul(v,radial[1]))))
        result.append(ring)
    return result

def ring(cx,cy,cz,rx,rz,n=48,squareness=.04,shift=0,tilt=0):
    values=[]
    for j in range(n):
        t=j*TAU/n
        h=math.cos(t); s=math.sin(t)
        radial=1+squareness*math.cos(4*t)+shift*math.cos(t)
        values.append((cx+rx*h*radial,cy+tilt*h,cz-rz*s*radial))
    return values

def serial(descriptors,n=48):
    return [ring(*row,n=n) for row in descriptors]

def bilateral(rings,side):
    if side==1:return rings
    return [[(-x,y,z) for x,y,z in reversed(r)] for r in rings]

def maxilla():
    # A lateral-to-medial outer section chain and its inward return. Every
    # antral interior contour has the same local section centre, with positive
    # tissue clearance to the corresponding original whole-bone contour.
    stations=[
        (42.5,22,18,2.6,4.4),(40,22,18.5,8.5,10.0),(36,21,19.0,13.6,14.2),
        (31,20,20,16.6,17.2),(25,19.5,22,17.1,17.6),(20,19.8,23,16.9,16.2),
        (16,21.3,22,15.7,13.3),(13,23.7,19.6,12.1,9.8),
        (11.5,26.8,17,6.9,6.1),(10.4,29.9,15.0,3.1,3.15),(9.65,30.1,14.5,2.2,2.4)]
    def antral_ring(row,scale):
        x,y,z,h,w=row
        result=[]
        for j in range(48):
            t=j*TAU/48
            u=math.cos(t); v=math.sin(t)
            relief=1+.095*math.cos(4*t)-.05*u
            zz=z+w*relief*v*scale
            yy=y+h*relief*u*scale
            result.append((x,yy,zz))
        return result
    rings=[antral_ring(row,1) for row in stations]
    factors=[.56,.59,.68,.73,.77,.79,.80,.80,.77,.72,.68]
    rings.extend(antral_ring(row,f) for row,f in zip(reversed(stations[1:]),reversed(factors[1:])))
    return [list(reversed(r)) for r in rings]


def zygomatic():
    return sweep([(44,43,20,2.5,2),(46,38,21,3.5,4.6),(50,32,19,5.1,6.5),
                 (56,31,9,5.4,6.1),(60,32,0,4.8,4.4),
                 (61,34,-12,3.8,3.2),(61,35,-24,2.0,2.0)],(0,1,0),36,4,
                 lambda s,t,h,v:(h*(1+.11*math.cos(3*t)),v*(1+.12*math.cos(2*t))))

def nasal():
    return serial([(5.2,28,44,3.5,1),(5.25,31,43.9,4.5,1.8),(5.1,36,40.7,4.7,2.1),
                   (4.6,41,38,4.1,2.25),(4.35,46,34.2,3.9,2.0),
                   (3.9,51,30.3,3.3,1.5),(3.55,53,29.5,2.8,1.15)],30)

def lacrimal():
    return serial([(14.5,39.0,22,1.15,2.5),(14.15,40.7,21.5,1.35,4.6),
                   (13.75,43.1,20.3,1.5,5.5),(13.35,46.5,18.2,1.25,5),
                   (12.9,49,17,1,3.2)],28)

def palatine():
    return sweep([(5,5.8,-14,4,2.5),(7,6,-10,6.6,3.0),(9,6.1,-5,8.5,2.2),
                  (10,6.05,.8,8.5,1.65),(10,5.8,5.6,7.4,1.4)],(0,1,0),36,4,
                 lambda s,t,h,v:(h*(1+.10*math.cos(3*t)),v))

def concha():
    # One smooth recurved sheet profile, never overlapping its free scroll edge.
    rows=list(smooth_frames([(7.4,14,-13,.95,1.35),(7.8,15,-8,1.5,2.2),(7.9,16,-1,1.9,2.7),
       (7.7,16.2,7,1.95,3.2),(7.7,16.1,15,1.9,3.0),(7.9,16,23,1.8,2.9),(7.9,15.6,29,1.45,2.2),
       (8.1,15,33,.8,1.1)],3))
    ring_rows=[]
    for x,y,z,w,h in rows:
        point=[]
        for j in range(36):
            t=j*TAU/36
            c=math.cos(t); s=math.sin(t)
            point.append((x+w*c,y+h*s-0.68*h*c*c+0.45*h*c,z))
        ring_rows.append(point)
    return ring_rows

def vomer():
    return sweep([(.0,7.2,-15,1.1,2.2),(.1,12,-11,1.2,6.8),(.1,18,-3,1.35,12.6),
                  (.3,22,8,1.15,14),(.4,24,18,1,13),(.35,25,27,1.1,9),
                  (.2,24.5,36,0.85,4)],(0,1,0),30,4)

def nose_floor(side):
    # Anterior palatal shelf is an explicit maxillary part; companion has
    # only the small sutural relief that leaves the two bones distinguishable.
    return bilateral(sweep([(6.6,5.1,6.5,5.9,1.45),(7.0,5.0,10.5,6.0,1.8),
                            (7.6,4.9,20,6.85,1.9),(8.0,5.0,29,7.2,1.9),
                            (7.0,5.4,36,6.35,1.75),(5.0,5.8,41,4.3,1.5)],(0,1,0),36,4),side)

def ethmoid_cell(x,y,z,rx,ry,rz):
    exterior=[(x,y-ry, z,rx*.31,rz*.29),(x,y-ry*.65,z,rx*.8,rz*.75),
              (x,y-ry*.15,z,rx,rz),(x,y+ry*.53,z-.3,rx*.79,rz*.82),
              (x-.8,y+ry*.91,z-.3,rx*.43,rz*.45)]
    interior=[(x-.75,y+ry*.86,z-.3,rx*.23,rz*.25),(x,y+ry*.49,z,rx*.52,rz*.58),
              (x,y-ry*.04,z,rx*.73,rz*.77),(x,y-ry*.52,z,rx*.49,rz*.50),
              (x,y-ry*.71,z,rx*.22,rz*.21)]
    return serial(exterior+interior,32)

def upper_orbit():
    points=[(10,52,29,1.5,1.55),(15,55,28,2.4,2.4),(24,56,25,2.9,2.7),
      (33,55,21,3.7,2.75),(42,50,16.2,2.9,2.7),(48,43,12,2.4,2.55)]
    return sweep(points,(0,0,1),26,4)

def orbit_back():
    return sweep([(16,42,-9,1.4,2.6),(24,39,-12,2.2,4),(31,38,-15,3.4,4.7),(40,37,-14,3.1,4.2),
                  (48,34,-10,2.2,3.6),(52,32,-6,1.5,3)],(0,1,0),28,4)

JAW=[
    (52,1,-46,3.6,4.0),(52,-5,-43,5.2,5.5),(52,-11,-39,7.6,7.0),
    (50,-19,-35,10.2,7.7),(48,-28,-29,9.4,10.5),(44,-34,-17,7.8,11.2),
    (38,-36,-1,7.1,11.0),(29,-37,14,7.3,10.15),(16,-39,25,7.3,9.0),
    (0,-40,30.7,7.6,9.3),(-16,-39,25,7.3,9.0),(-29,-37,14,7.3,10.15),
    (-38,-36,-1,7.1,11.0),(-44,-34,-17,7.8,11.2),(-48,-28,-29,9.4,10.5),
    (-50,-19,-35,10.2,7.7),(-52,-11,-39,7.6,7.0),(-52,-5,-43,5.2,5.5),(-52,1,-46,3.6,4.0)]
CANAL=[
    (41,-19,-31,2.5,2.2),(45,-19.8,-30.0,2.15,2.1),(48,-23.8,-27,2.15,2.2),
    (47.0,-30.5,-19,2.5,2.15),(41,-35.5,-6,2.4,2.3),(35,-37,6,2.15,2.15),
    (28.6,-37,15,2.05,2.0),(27.2,-36,21,1.9,1.9),(27.2,-35,28,2.15,2)]

def jaw_rings():
    def angle(s,t,h,v):
        # Preserve ramus notch above a raised anterior coronoid shoulder.
        edge=min(s,1-s)
        ridge=math.exp(-((edge-.119)/.041)**2)*max(0,math.sin(t))**2
        return h,v+7.5*ridge
    rings=sweep(JAW,(0,1,0),48,4,angle)
    result=[]
    for ring in rings:
        row=[]
        for x,y,z in ring:
            insertion=min(1.,max(0.,(y+17.5)/11.0))**2
            coronoid=7.2*math.exp(-((z+28.25)/3.0)**2)
            notch=2.45*math.exp(-((z+35.0)/3.2)**2)
            shift=insertion*(coronoid-notch)
            row.append((x,y+shift,z))
        result.append(row)
    return result

def canal(side):
    rows=list(reversed(CANAL))
    return bilateral(sweep(rows,(0,1,0),24,4),side)

def occupant(side):
    stations=[(x,y,z,r*.74,s*.76) for x,y,z,r,s in CANAL[1:-1]]
    stations[0]=(*stations[0][:3],.76,.67)
    stations[-1]=(*stations[-1][:3],.78,.65)
    return bilateral(sweep(list(reversed(stations)),(0,1,0),22,4),side)

def temporal_fossa():
    rows=[]
    for x,cy,cz,ry,rz in [(44.5,5.2,-45.5,1.8,4.2),(46.5,5.7,-45.5,2,5.5),
      (50,6.1,-45.5,2.25,6.5),(54,6.0,-45.5,2.2,6.9),(58,5.8,-45.2,2,6.0),(61,5.6,-44.5,1.7,4.4)]:
        rows.append([(x,cy+ry*math.cos(t)+.55*math.cos(2*t),cz+rz*math.sin(t))
                     for t in (j*TAU/32 for j in range(32))])
    return rows

def parts():
    for side,label in ((1,'left'),(-1,'right')):
        for name,profile in [('maxilla',maxilla),('zygomatic',zygomatic),('nasal',nasal),
            ('lacrimal',lacrimal),('palatine',palatine),('inferior-nasal-concha',concha),
            ('temporal-mandibular-fossa-context',temporal_fossa),('frontal-orbital-rim-context',upper_orbit),('posterior-orbital-plate-context',orbit_back)]:
            yield f'{label}-{name}',bilateral(profile(),side)
        yield f'{label}-maxillary-palatal-process',nose_floor(side)
        for i,(x,y,z,rx,ry,rz) in enumerate([(10,40,-1,3,4.1,3.8),(10.2,40,7.0,3.3,4.3,3.35),
            (9.8,45.6,2.4,2.6,1.95,3.3),(10,39.7,14.3,2.6,3.7,3.0)],1):
            yield f'{label}-ethmoid-air-cell-{i}',bilateral(ethmoid_cell(x,y,z,rx,ry,rz),side)
        yield f'{label}-inferior-alveolar-neurovascular-bundle',occupant(side)
    yield 'vomer',vomer()
    yield 'mandible',jaw_rings()
