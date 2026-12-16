"""Phase24: exact arithmetic criterion for all cyclic triple packings.
Every admissible triple reduces to a repeated or a unimodular triple.
No optimum data in the predictor or construction. Uses Phase23 coloring.
"""
from pathlib import Path
from itertools import permutations
from collections import Counter
from math import gcd
from hashlib import sha256
import json,runpy
P=Path(__file__).parent
B=runpy.run_path(str(P/'phase23-immersed-coloring.py'))
A=B['C']['A'];read=A['read']
PERM=list(permutations(range(3)))
SIG=[(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)) for p in PERM]
def det(u,v):return u[0]*v[1]-u[1]*v[0]
def sub(u,v):return u[0]-v[0],u[1]-v[1]
def add(u,v):return u[0]+v[0],u[1]+v[1]
def mul(k,u):return k*u[0],k*u[1]
def chi(v):return (v[1]-v[0])%3
def w(v):return max(abs(v[0]),abs(v[1]),abs(sum(v)))
def residue(v,N,a,b):return (a*v[0]+b*v[1])%N
def counts(S,h,N,a,b):
    if any(min(x,y)<0 or x+y>2*h for x,y in S):return None
    if tuple(map(sum,zip(*S)))!=(2*h,2*h):return None
    m=(N-h)//3
    assert (N-h)%3==0
    if any(residue(add(x,(2*m,2*m)),N,a,b) for x in S):return None
    D=det(sub(S[1],S[0]),sub(S[2],S[0]))
    assert D%N==0
    d=D//N
    C=[(2*h-x-y,x,y) for x,y in S]
    nums=[sum(C[i][p[i]] for i in range(3))-h+s*d for p,s in zip(PERM,SIG)]
    # Phase24 integrality is automatic for every centroid triple in the coset.
    assert all(x%3==0 for x in nums),(N,a,b,h,S,nums)
    if min(nums)<0:return None
    return [x//3 for x in nums],d
def points(N,a,b,h):
    m=(N-h)//3;r=(-2*m*(a+b))%N
    g=gcd(b,N);n=N//g
    x0=(r*pow(a,-1,g))%g if g>1 else 0
    inv=pow(b//g,-1,n) if n>1 else 0
    out=[]
    for x in range(x0,2*h+1,g):
        t=r-a*x;assert t%g==0
        y0=(t//g*inv)%n if n>1 else 0
        out.extend((x,y) for y in range(y0,2*h-x+1,n))
    assert len(out)<= (2*h//g+1)*(2*h//n+1)
    return out
def admissible(N,a,b,h):
    S=points(N,a,b,h);Q=set(S)
    trials=0
    for i,x in enumerate(S):
        for y in S[i:]:
            z=(2*h-x[0]-y[0],2*h-x[1]-y[1])
            if z<y or z not in Q:continue
            trials+=1
            r=counts((x,y,z),h,N,a,b)
            if r is not None:return dict(S=[x,y,z],counts=r[0],index=r[1],points=len(S),trials=trials)
    return None
def midpoint_seam(S,X):
    Y=sub(tuple(map(sum,zip(*S))),mul(2,X))
    return [X,X,Y]
def collinear(S,N,a,b):
    base=min(S);v=sub(max(S),base)
    if v==(0,0):return [base]*3
    t=gcd(*v);d0=(v[0]//t,v[1]//t)
    z=N//gcd(N,residue(d0,N,a,b))
    d=mul(z,d0)
    k=[]
    for x in S:
        e=sub(x,base);j=e[0]//d[0] if d[0] else e[1]//d[1]
        assert mul(j,d)==e
        k.append(j)
    j,r=divmod(sum(k),3)
    X=add(base,mul(j+(r==2),d))
    return midpoint_seam(S,X)
def edge_content(u,N,a,b):
    z=gcd(*u);v=(u[0]//z,u[1]//z)
    k=N//gcd(N,residue(v,N,a,b))
    assert z%k==0
    return z//k,mul(k,v)
def eg(a,b):
    if b==0:return abs(a),1 if a>=0 else -1,0
    d,x,y=eg(b,a%b)
    return d,y,x-(a//b)*y
def basis_coords(u,v,N,a,b):
    """For primitive u in Lambda, use a positive basis (u,gamma), return v coords."""
    z=gcd(*u);x,y=u[0]//z,u[1]//z
    _,s,r0=eg(x,y);r=-r0
    assert x*s-y*r==1 and N//gcd(N,residue((x,y),N,a,b))==z
    n=N//z;k=residue((x,y),N,a,b);j=residue((r,s),N,a,b)
    tau=(-(n*j//gcd(k,N))*pow(k//gcd(k,N),-1,z))%z if z>1 else 0
    g=(n*r+tau*x,n*s+tau*y)
    assert det(u,g)==N and residue(g,N,a,b)==0
    K=det(v,g);D=det(u,v)
    assert K%N==D%N==0
    return K//N,D//N
def reduce(S,h,N,a,b):
    S=list(map(tuple,S));ops=[]
    while True:
        z=counts(S,h,N,a,b);assert z is not None
        n,d=z
        if d<0:S[1],S[2]=S[2],S[1];continue
        if d==0:
            T=collinear(S,N,a,b);assert counts(T,h,N,a,b) is not None
            if len(set(S))==3:ops.append('collinear')
            return T,ops
        if d==1:return S,ops
        # Even edge content supplies a point of the medial triangle.
        # Odd nonprimitive edge permits a convex transposition contraction.
        done=False
        for i,j in ((0,1),(1,2),(2,0)):
            c,v=edge_content(sub(S[j],S[i]),N,a,b)
            if c==1:continue
            if c%2==0:
                X=add(S[i],mul(c//2,v));T=midpoint_seam(S,X)
                assert counts(T,h,N,a,b) is not None
                ops.append('even_edge');return T,ops
            T=S[:];T[i]=add(S[i],v);T[j]=sub(S[j],v)
            r=counts(T,h,N,a,b);assert r is not None and 0<r[1]<d
            S=T;ops.append('edge_contraction');done=True;break
        if done:continue
        # All edges primitive. Normalize to (0,0),(1,0),(k,d) in Lambda.
        u,v=sub(S[1],S[0]),sub(S[2],S[0]);k,dd=basis_coords(u,v,N,a,b)
        assert dd==d and gcd(k,d)==gcd(k-1,d)==1
        # Search integer barycentric numerator vectors of a medial point.
        # x = ceil(k*y/d) in normalized coordinates; can use k mod d.
        k%=d;mid=None
        for y in range(1,d//2+1):
            x=(k*y+d-1)//d
            bary=(d-d*x+(k-1)*y,d*x-k*y,y)
            if min(bary)>=0 and 2*max(bary)<=d:
                mid=bary;break
        def barypoint(r):
            t=tuple(sum(r[i]*S[i][j] for i in range(3)) for j in range(2))
            assert t[0]%d==t[1]%d==0
            x=t[0]//d,t[1]//d
            assert residue(sub(x,S[0]),N,a,b)==0
            return x
        if mid is not None:
            T=midpoint_seam(S,barypoint(mid));assert counts(T,h,N,a,b) is not None
            ops.append('medial');return T,ops
        # Flatness + elementary slice proof limits medial-free primitive d>1 to 7.
        assert d==7 and k in (3,5),(N,a,b,h,S,d,k)
        r=(2,4,1) if k==3 else (4,2,1)
        T=[barypoint(r[i:]+r[:i]) for i in range(3)]
        z=counts(T,h,N,a,b);assert z is not None and abs(z[1])==1
        S=T;ops.append('index7')
def pack_repeated(N,a,b,h,S):
    assert S[0]==S[1]
    W=sub(S[2],S[0])
    # W congruent to 2N(1,1) modulo 3 Lambda, cancels color holonomy.
    v=sub((2*N,2*N),W)
    assert v[0]%3==v[1]%3==0 and residue((v[0]//3,v[1]//3),N,a,b)==0
    assert chi(W)==0
    x,y=W;s=max(-x,-y,x+y)
    steps=((s-x-y)//3,(s+x)//3,(s+y)//3)
    assert min(steps)>=0 and sum(steps)==s<=h
    assert (3*steps[1]-s,3*steps[2]-s)==W
    slots=(0,a,b);corner=Counter();cross=Counter();source={};site=0
    for k,n in enumerate(steps):
        for _ in range(n):
            corner[site]+=1
            i,j=(k+1)%3,(k+2)%3
            e=(k,(site+slots[k]-slots[i])%N)
            if e in source:assert source[e]==site
            source[e]=site;cross[e]+=1
            site=(site+3*slots[k]-a-b)%N
    assert site==0 and sum(corner.values())==s
    D=set(corner)
    bad=[e for e,n in cross.items() if n%3==2]
    charges=Counter(source[e] for e in bad)
    assert all(2*c<=corner[x] and c<=corner[x]-1 for x,c in charges.items())
    D.update(v for k,v in bad);assert len(D)<=s
    adj=[[] for _ in range(N)]
    for k in range(3):
        i,j=(k+1)%3,(k+2)%3;step=(slots[i]-slots[j])%N
        for v in range(N):
            t=(v+step)%N
            if v in D or t in D:continue
            z=(1+cross[k,v])%3;assert z
            adj[v].append((t,z));adj[t].append((v,-z))
    color={}
    for v in range(N):
        if v in D or v in color:continue
        color[v]=0;todo=[v]
        for x in todo:
            for y,z in adj[x]:
                c=(color[x]+z)%3
                if y in color:assert color[y]==c
                else:color[y]=c;todo.append(y)
    F=sorted(max(([x for x,c in color.items() if c==k] for k in range(3)),key=len))
    assert len(F)>=(N-h)//3
    return F,dict(steps=s,deleted=len(D),bad_edges=len(bad))
def pack(N,a,b,h,rec):
    S,ops=reduce(rec['S'],h,N,a,b);n,d=counts(S,h,N,a,b)
    if d==0:
        F,extra=pack_repeated(N,a,b,h,S);method='repeated'
    else:
        assert d==1
        z=B['pack_basis'](N,a,b,h,dict(S=S,counts=n,index=d))
        F=z['witness'];extra=dict(deleted=z['deleted']);method='basis'
    m=(N-h)//3
    F=F[:m];assert len(F)==m and len({(x+t)%N for x in F for t in (0,a,b)})==3*m
    return dict(witness=F,reduction=ops,terminal_S=S,method=method,**extra)
def solve(N,a,b):
    assert N>=3 and len({0,a,b})==3 and gcd(N,gcd(a,b))==1
    # monotone in h; doubling/binary with guaranteed m=0 endpoint.
    h0=N%3;lo=-1;hi=(N-h0)//3;k=0;checks=0
    while True:
        rec=admissible(N,a,b,h0+3*k);checks+=1
        if rec:hi=k;break
        lo=k;k=min(hi,1 if k==0 else 2*k)
        assert k>lo
    while hi-lo>1:
        k=(hi+lo)//2;r=admissible(N,a,b,h0+3*k);checks+=1
        if r:hi,rec=k,r
        else:lo=k
    h=h0+3*hi;res=pack(N,a,b,h,rec)
    return dict(m=(N-h)//3,h=h,checks=checks,initial=rec,**res)
def main():
    E=read('phase21-compressed-bound-results.json')
    rows=[];ops=Counter()
    for cohort in ('old','new','shapes'):
        for r in E[cohort]:
            N,a,b,q=[r[k] for k in ('N','a','b','q')]
            z=solve(N,a,b);assert z['m']==r['m'],(cohort,q,N,a,b,z,r['m'])
            ops.update(z['reduction'])
            rows.append(dict(cohort=cohort,q=q,N=N,a=a,b=b,**z))
    out=dict(summary=dict(controls=len(rows),original_prime_controls=188,shape_rank2_controls=92,exact=len(rows),
             initial_index_histogram=dict(Counter(str(r['initial']['index']) for r in rows)),
             reductions=dict(ops),checks=sum(r['checks'] for r in rows),max_points=max(r['initial']['points'] for r in rows)),
             rows=rows,inputs={f:sha256((P/f).read_bytes()).hexdigest() for f in ('phase21-compressed-bound-results.json','phase23-immersed-coloring.py')})
    (P/'phase24-exact-results.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(out['summary'],indent=2))
if __name__=='__main__':main()
