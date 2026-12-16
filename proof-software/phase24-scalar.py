"""Phase24 scalar exact optimum: compatible winding or basis with six forms.
O(N) lattice-vector candidates; O(log N) integer gcd operations per primitive
vector; constant-size piecewise linear minimization for second basis vector.
Also returns the exact unrounded leading lattice functional (rate scale).
"""
from pathlib import Path
from math import gcd
from hashlib import sha256
import json,runpy
P=Path(__file__).parent
A=runpy.run_path(str(P/'phase24-exact.py'))
read=A['read'];det=A['det'];add=A['add'];sub=A['sub'];mul=A['mul'];w=A['w']
PERM=A['PERM'];SIG=A['SIG'];res=A['residue'];eg=A['eg']
def lattice(N,a,b,R):
    g=gcd(b,N);n=N//g
    inv=pow(b//g,-1,n) if n>1 else 0
    for x in range((-R)+R%g,R+1,g):
        t=(-a*x//g*inv)%n if n>1 else 0
        lo=max(-R,-R-x);hi=min(R,R-x)
        for y in range(lo+(t-lo)%n,hi+1,n):
            assert res((x,y),N,a,b)==0
            yield x,y
def in_coset(v,N,a,b):
    x,y=sub(v,(2*N,2*N))
    return x%3==y%3==0 and res((x//3,y//3),N,a,b)==0
def seam_cost(v):return max(-v[0],-v[1],sum(v))
def linear(l,m):
    x,y=l;u,v=m
    # PERM lexicographic 012,021,102,120,201,210
    return [-x-v,-y-u,x+y-v,u+v-y,x+y-u,u+v-x]
def gamma(l,N,a,b):
    z=gcd(*l);x,y=l[0]//z,l[1]//z
    k=res((x,y),N,a,b)
    if N//gcd(k,N)!=z:return None
    _,s,r0=eg(x,y);r=-r0
    assert x*s-y*r==1
    n=N//z;j=res((r,s),N,a,b)
    t=(-(n*j//gcd(k,N))*pow(k//gcd(k,N),-1,z))%z if z>1 else 0
    m=(n*r+t*x,n*s+t*y)
    assert det(l,m)==N and res(m,N,a,b)==0
    return m
def min_envelope(V,D):
    # Convex maximum of six affine functions of integer k, with both signs of slope.
    assert min(D)<0<max(D)
    K={0}
    for i,x in enumerate(V):
        for j,y in enumerate(V[:i]):
            if D[i]==D[j]:continue
            k=(y-x)//(D[i]-D[j])
            K.update((k,k+1))
    return min((max(x+k*d for x,d in zip(V,D)),k) for k in K)
def solve(N,a,b,construct=True):
    assert N>=3 and len({0,a,b})==3 and gcd(N,gcd(a,b))==1
    hs=N;W=(-N,-N);scan=0
    for v in lattice(N,a,b,2*N):
        scan+=1
        if in_coset(v,N,a,b) and seam_cost(v)<hs:hs,W=seam_cost(v),v
    best=hs;lead=hs;basis=None;leading_basis=None;directions=0;primitives=0
    if hs:
        for l in lattice(N,a,b,2*hs):
            if l==(0,0):continue
            directions+=1;g=gamma(l,N,a,b)
            if g is None:continue
            primitives+=1
            r=next((k for k in range(3) if in_coset(add(l,add(g,mul(k,l))),N,a,b)),None)
            if r is None:continue
            v=add(g,mul(r,l));L=linear(l,v);M=linear(l,add(v,mul(3,l)))
            D=[y-x for x,y in zip(L,M)]
            z,k=min_envelope(L,D)
            if z<lead:lead=z;leading_basis=(l,add(v,mul(3*k,l)))
            T=[x-s for x,s in zip(L,SIG)]
            h,k=min_envelope(T,D)
            assert h%3==N%3
            if h<best:
                best=h;basis=(l,add(v,mul(3*k,l)))
    assert 0<=best<=N and best%3==N%3 and abs(best-lead)<=1
    out=dict(m=(N-best)//3,h=best,leading=lead,seam_cost=hs,seam_W=W,
             basis=basis,leading_basis=leading_basis,lattice_scans=scan,directions=directions,primitives=primitives)
    if construct:
        if basis is None:
            v=sub((2*best,2*best),W)
            assert v[0]%3==v[1]%3==0
            X=(v[0]//3,v[1]//3);S=[X,X,add(X,W)]
        else:
            l,m=basis;v=sub(sub((2*best,2*best),l),m)
            assert v[0]%3==v[1]%3==0
            X=(v[0]//3,v[1]//3);S=[X,add(X,l),add(X,m)]
        rec=A['counts'](S,best,N,a,b)
        assert rec is not None
        F=A['pack'](N,a,b,best,dict(S=S,counts=rec[0],index=rec[1]))
        assert not F['reduction']
        out.update(witness=F['witness'],method=F['method'],S=S,counts=rec[0])
    return out
def main():
    E=read('phase24-exact-results.json');H=read('phase24-shapes-results.json')
    rows=[];shapes=[]
    for r in E['rows']:
        N,a,b,q=[r[k] for k in ('N','a','b','q')]
        z=solve(N,a,b);assert z['m']==r['m'],(N,a,b,z,r['m'])
        rows.append(dict(cohort=r['cohort'],q=q,N=N,a=a,b=b,**z))
    for r in H['rows']:
        N,a,b,q=[r[k] for k in ('N','a','b','q')]
        z=solve(N,a,b);assert z['m']==r['m']
        shapes.append(dict(q=q,N=N,a=a,b=b,**z))
    from collections import Counter
    s=dict(prime_and_rank2_controls=len(rows),shape_controls=len(shapes),literal_witnesses=len(rows)+len(shapes),
           leading_error_histogram=dict(Counter(str(r['h']-r['leading']) for r in rows+shapes)),
           max_seam_lattice_scans=max(r['lattice_scans'] for r in rows+shapes),
           max_basis_direction_scans=max(r['directions'] for r in rows+shapes),
           prime_basis_controls=sum(r['method']=='basis' and r['cohort']!='shapes' for r in rows),
           shape_basis_controls=sum(r['method']=='basis' for r in shapes))
    out=dict(summary=s,rows=rows,shapes=shapes,inputs={f:sha256((P/f).read_bytes()).hexdigest() for f in ('phase24-exact.py','phase24-exact-results.json','phase24-shapes-results.json')})
    (P/'phase24-scalar-results.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(s,indent=2))
if __name__=='__main__':main()
