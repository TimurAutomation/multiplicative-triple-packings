"""Phase23: arbitrary (possibly immersed) basis-theta => packing by mod-3
edge cocycle, deleting at most h+2 vertices. No embedding or height test.
Every positive result is checked against the original translate packing."""
from pathlib import Path
from itertools import permutations
from collections import Counter,deque
from hashlib import sha256
import json,random,runpy
P=Path(__file__).parent
C=runpy.run_path(str(P/'phase21-compressed-bound.py'))
PERM=list(permutations(range(3)))
EV=[i for i in range(6) if C['SIG'][i]==1]
OD=[i for i in range(6) if C['SIG'][i]==-1]
SHARED={(e,o):next((i,PERM[e][i]) for i in range(3) if PERM[e][i]==PERM[o][i]) for e in EV for o in OD}
A=((0,0),(1,0),(0,1))

def pack_basis(N,a,b,h,rec,seed=0):
    S=[tuple(x) for x in rec['S']]
    if rec['index']==-1:S[1],S[2]=S[2],S[1]
    n,d=C['counts'](S,h,N);assert d==1
    assert (S[1][1]-S[1][0]-S[0][1]+S[0][0])%3==1
    assert (S[2][1]-S[2][0]-S[0][1]+S[0][0])%3==2
    rng=random.Random(seed)
    even=[i for i in EV for _ in range(n[i])]
    odd=[i for i in OD for _ in range(n[i])]
    rng.shuffle(even);rng.shuffle(odd);p,q=even[:2]
    paths=[[] for _ in range(3)]
    for e,o in zip(even[2:],odd,strict=True):
        t,k=SHARED[e,o];paths[t].append(k)
    for path in paths:rng.shuffle(path)
    slots=(0,a,b);corners=Counter();cross=Counter();source={}
    ends=[];lifts=[];U=Counter();V=Counter({0:1})
    for t,path in enumerate(paths):
        i=PERM[p][t];site=slots[i];x,y=A[i]
        corners[site]+=1
        for k in path:
            u=(site+slots[k])%N;v=(u-a-b+slots[k])%N
            U[u]+=1;V[v]+=1
            i,j=(k+1)%3,(k+2)%3
            e=(k,(site+slots[k]-slots[i])%N)
            if e in source:assert source[e]==site
            source[e]=site;cross[e]+=1
            site=(site+3*slots[k]-a-b)%N
            x+=3*A[k][0]-1;y+=3*A[k][1]-1
            corners[site]+=1
        k=PERM[q][t]
        ends.append((site+slots[k])%N)
        lifts.append((x+A[k][0],y+A[k][1]))
    assert len(set(ends))==1;U[ends[0]]+=1
    l=C['sub'](lifts[1],lifts[0]);m=C['sub'](lifts[2],lifts[0])
    assert (l,m)==(C['sub'](S[1],S[0]),C['sub'](S[2],S[0]))
    assert C['det'](l,m)==N
    assert sum(corners.values())==h+2 and sum(cross.values())==h-1
    D=set(corners)
    bad=[e for e,count in cross.items() if count%3==2]
    charges=Counter(source[e] for e in bad)
    assert all(2*c<=corners[x] and c<=corners[x]-1 for x,c in charges.items())
    D.update(v for k,v in bad)
    assert len(D)<=h+2
    adj=[[] for _ in range(N)]
    for k in range(3):
        i,j=(k+1)%3,(k+2)%3
        step=(slots[i]-slots[j])%N
        for v in range(N):
            w=(v+step)%N
            if v in D or w in D:continue
            z=(1+cross[k,v])%3
            assert z
            adj[v].append((w,z));adj[w].append((v,-z))
    color={}
    for v in range(N):
        if v in D or v in color:continue
        color[v]=0;todo=[v]
        for x in todo:
            for y,z in adj[x]:
                c=(color[x]+z)%3
                if y in color:assert color[y]==c,(N,a,b,h,seed,x,y,z)
                else:color[y]=c;todo.append(y)
    groups=[[x for x,c in color.items() if c==k] for k in range(3)]
    F=sorted(max(groups,key=len));assert len(F)>=(N-h)//3
    assert len({(x+t)%N for x in F for t in (0,a,b)})==3*len(F)
    return dict(witness=F,deleted=len(D),distinct_corners=len(corners),duplicate_corners=h+2-len(corners),bad_edges=len(bad),max_edge_cross=max(cross.values(),default=0),duplicate_U=h-len(U),duplicate_V=h-len(V),branch=[PERM[p],PERM[q]],paths=paths)

def main():
    R=C['read']('phase21-compressed-bound-results.json')
    rows=[];stats=Counter()
    for cohort in ('old','new','shapes'):
        for r in R[cohort]:
            if r['method']!='rotation_candidate':continue
            q,N,a,b,h=[r[k] for k in ('q','N','a','b','h')]
            for seed in range(24):
                z=pack_basis(N,a,b,h,r['certificate'][0],seed)
                assert len(z['witness'])==r['m']
                stats['tests']+=1
                stats['duplicated_corner_controls']+=z['duplicate_corners']>0
                stats['repeated_triangle_controls']+=bool(z['duplicate_U'] or z['duplicate_V'])
                stats['bad_edge_controls']+=bool(z['bad_edges'])
                stats['bad_edges_total']+=z['bad_edges']
                stats['max_crossing_multiplicity']=max(stats['max_crossing_multiplicity'],z['max_edge_cross'])
                if seed==0:rows.append(dict(cohort=cohort,q=q,N=N,a=a,b=b,h=h,**z))
    out=dict(summary=dict(cases=len(rows),**stats),rows=rows,inputs={f:sha256((P/f).read_bytes()).hexdigest() for f in ('phase21-compressed-bound.py','phase21-compressed-bound-results.json')})
    (P/'phase23-immersed-coloring-results.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(out['summary'],indent=2))
if __name__=='__main__':main()
