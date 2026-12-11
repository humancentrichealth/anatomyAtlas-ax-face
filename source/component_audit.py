# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import json
from collections import Counter,defaultdict
from itertools import product
import author as a

def mapped_report(root):
    metadata=json.loads((root/'geometry-screen.json').read_bytes())
    paths=list((root/'export/components').glob('*.10d'))
    mesh=a.native.decode_geometry(root/'export/profile-assembly.10d')
    key=lambda p:tuple(round(10000*x) for x in p)
    bins=defaultdict(list)
    for path in paths:
        points,faces=a.native.decode_geometry(path)
        for p in points:bins[key(p)].append((p,path.stem))
    def identify(p):
        x,y,z=key(p)
        near=[(sum((u-v)**2 for u,v in zip(p,s)),name) for i,j,k in product((-1,0,1),repeat=3)
              for s,name in bins[x+i,y+j,z+k]]
        return min(near,default=(float('inf'),'unresolved'))[1]
    crosses=metadata['intersection']['properNonAdjacentCrossings']
    ids=sorted({int(i) for values in crosses for i in values})
    owners={i:Counter(identify(mesh[0][k]) for k in mesh[1][i]).most_common(1)[0][0] for i in ids}
    result=defaultdict(list)
    for i,j in crosses:
        pair=' / '.join(sorted((owners[i],owners[j])))
        points=[mesh[0][k] for f in (i,j) for k in mesh[1][f]]
        result[pair].append([round(1000*sum(p[t] for p in points)/len(points),2) for t in range(3)])
    for pair, ps in sorted(result.items(),key=lambda kv:-len(kv[1])):
        print(len(ps),pair,[tuple(round(q,1) for q in range_values) for range_values in zip(*[(min(p[i] for p in ps),max(p[i] for p in ps)) for i in range(3)])])
    return result

if __name__=='__main__':
    import sys
    p=a.RUN/sys.argv[1]/sys.argv[2]
    a.native.save(p/'intersection-regions.json',mapped_report(p))
