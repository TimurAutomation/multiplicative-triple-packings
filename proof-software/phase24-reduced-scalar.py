"""Phase24: constant-size search in a Gauss-reduced lattice basis.
Exact scalar optimum in O(log N) arithmetic reduction steps given N,a,b.
No iteration over the N group elements unless a literal witness is requested.
"""
from pathlib import Path
from math import gcd,isqrt
from hashlib import sha256
import json,runpy,argparse
P=Path(__file__).parent
A=runpy.run_path(str(P/'phase24-scalar.py'))
read=A['read'];det=A['det'];add=A['add'];sub=A['sub'];mul=A['mul'];w=A['w'];eg=A['eg']
SIG=A['SIG'];linear=A['linear'];cost=A['seam_cost'];env=A['min_envelope']
K=10
def dot(x,y):return x[0]*y[0]+x[1]*y[1]
def reduced(N,a,b):
    g=gcd(b,N);n=N//g
    U=(g,(-a*pow(b//g,-1,n))%n if n>1 else 0);V=(0,n)
    iters=0
    while True:
        iters+=1
        if dot(U,U)>dot(V,V):U,V=V,mul(-1,U)
        d=dot(U,U);p=dot(U,V)
        if 2*abs(p)<=d:break
        t=(2*p+d)//(2*d)
        V=sub(V,mul(t,U))
    assert det(U,V)==N and dot(U,U)<=dot(V,V) and 2*abs(dot(U,V))<=dot(U,U)
    assert (a*U[0]+b*U[1])%N==(a*V[0]+b*V[1])%N==0
    return U,V,iters
def solve(N,a,b,construct=False):
    a%=N;b%=N
    assert N>=3 and len({0,a,b})==3 and gcd(N,gcd(a,b))==1
    U,V,iters=reduced(N,a,b);mark=(2*N,2*N)
    r=(det(mark,V)//N)%3;s=(det(U,mark)//N)%3
    assert det(mark,V)%N==det(U,mark)%N==0
    def vec(x,y):return add(mul(x,U),mul(y,V))
    hs=N;W=(-N,-N);seam_tests=0
    for j in range(-K,K+1):
        if j%3!=s:continue
        x=vec(r,j);dx=mul(3,U)
        h,k=env([-x[0],-x[1],sum(x)],[-dx[0],-dx[1],sum(dx)])
        seam_tests+=1
        if h<hs:hs,W=h,add(x,mul(k,dx))
    assert A['in_coset'](W,N,a,b) and cost(W)==hs
    best=hs;lead=hs;basis=None;leading_basis=None;basis_tests=0
    if hs:
        for j in range(-K,K+1):
            for l in range(-K,K+1):
                if (j+l)%3!=s or gcd(j,l)!=1:continue
                g,x,y=eg(l,-j);assert g==1 and x*l-y*j==1
                for t in range(3):
                    if (x+y+(j+l)*t)%3!=r:continue
                    p=vec(x+j*t,j);q=vec(y+l*t,l)
                    dp=mul(3*j,U);dq=mul(3*l,U)
                    assert det(p,q)==N and A['in_coset'](add(p,q),N,a,b)
                    L=linear(p,q);D=linear(dp,dq)
                    f,k=env(L,D)
                    if f<lead:lead=f;leading_basis=(add(p,mul(k,dp)),add(q,mul(k,dq)))
                    h,k=env([v-sign for v,sign in zip(L,SIG)],D)
                    assert h%3==N%3
                    basis_tests+=1
                    if h<best:
                        best=h;basis=(add(p,mul(k,dp)),add(q,mul(k,dq)))
    assert 0<=best<=N and best%3==N%3 and abs(best-lead)<=1
    ans=dict(N=N,a=a,b=b,m=(N-best)//3,h=best,leading=lead,seam_cost=hs,seam_W=W,
             basis=basis,leading_basis=leading_basis,reduced_basis=[U,V],mark=[r,s],
             reduction_steps=iters,seam_tests=seam_tests,basis_tests=basis_tests)
    if construct:
        if basis is None:
            v=sub((2*best,2*best),W);assert v[0]%3==v[1]%3==0
            x=(v[0]//3,v[1]//3);S=[x,x,add(x,W)]
        else:
            p,q=basis;v=sub(sub((2*best,2*best),p),q)
            assert v[0]%3==v[1]%3==0
            x=(v[0]//3,v[1]//3);S=[x,add(x,p),add(x,q)]
        rec=A['A']['counts'](S,best,N,a,b);assert rec is not None
        F=A['A']['pack'](N,a,b,best,dict(S=S,counts=rec[0],index=rec[1]))
        assert not F['reduction'];ans.update(witness=F['witness'],S=S,counts=rec[0],method=F['method'])
    return ans
def factors(n):
    F=[];d=2
    while d*d<=n:
        if n%d==0:
            F.append(d)
            while n%d==0:n//=d
        d=3 if d==2 else d+2
    if n>1:F.append(n)
    return F
def prime_component(q):
    # Bounded CLI conversion: deterministic trial division / BSGS.
    # No claim of polylog complexity in q for this prerequisite.
    if q<=3 or any(q%d==0 for d in range(2,isqrt(q)+1)):
        raise ValueError('q must be prime >3')
    n=q-1;F=factors(n)
    g=next(t for t in range(2,q) if all(pow(t,n//p,q)!=1 for p in F))
    k=isqrt(n)+1
    if k>250000:raise ValueError('BSGS size cap; supply component N,a,b instead')
    M={};x=1
    for i in range(k):
        M.setdefault(x,i);x=x*g%q
    step=pow(x,-1,q)
    def log(t):
        y=t
        for j in range(k+1):
            if y in M:
                z=(j*k+M[y])%n
                assert pow(g,z,q)==t
                return z
            y=y*step%q
        raise AssertionError
    a,b=log(2),log(3);c=gcd(n,gcd(a,b));N=n//c
    return N,a//c,b//c,c,pow(g,c,q)
def main():
    H=read('phase24-scalar-results.json');rows=[];shapes=[]
    for group,out in (('rows',rows),('shapes',shapes)):
        for r in H[group]:
            N,a,b,q=[r[k] for k in ('N','a','b','q')]
            z=solve(N,a,b,True)
            assert (z['m'],z['leading'],z['seam_cost'])==(r['m'],r['leading'],r['seam_cost'])
            if group=='rows' and r['cohort']!='shapes':
                NN,aa,bb,c,g=prime_component(q)
                z2=solve(NN,aa,bb)
                assert NN==N and z2['m']==z['m'] and z2['leading']==z['leading']
                assert len({pow(g,(x+t)%N,q) for x in solve(NN,aa,bb,True)['witness'] for t in (0,aa,bb)})==3*z['m']
            out.append(dict(q=q,cohort=r.get('cohort','shapes'),**z))
    s=dict(controls=len(rows)+len(shapes),original_prime_controls=188,shape_controls=len(shapes),
           max_basis_tests=max(r['basis_tests'] for r in rows+shapes),
           max_seam_tests=max(r['seam_tests'] for r in rows+shapes),
           max_reduction_steps=max(r['reduction_steps'] for r in rows+shapes),
           bound_K=K,prime_conversion_checks=188)
    out=dict(summary=s,rows=rows,shapes=shapes,inputs={f:sha256((P/f).read_bytes()).hexdigest() for f in ('phase24-scalar.py','phase24-scalar-results.json')})
    (P/'phase24-reduced-results.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(s,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--component',nargs=3,type=int,metavar=('N','a','b'))
    p.add_argument('--prime',type=int)
    p.add_argument('--witness',action='store_true')
    x=p.parse_args()
    if x.component is not None:
        print(json.dumps(solve(*x.component,x.witness),indent=2))
    elif x.prime is not None:
        N,a,b,c,g=prime_component(x.prime);z=solve(N,a,b,x.witness)
        z.update(q=x.prime,component_index=c,full_maximum=c*z['m'],generator=g)
        print(json.dumps(z,indent=2))
    else:main()
