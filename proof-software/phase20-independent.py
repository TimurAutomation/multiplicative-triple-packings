"""Independent arithmetic closeout and out-of-cohort prime controls.
No phase20 producer imports. Derive all geometry from original modular products.
Do not use retained maxima until after prediction.
"""
from pathlib import Path
from itertools import permutations
from math import gcd,isqrt
from hashlib import sha256
import json
P=Path(__file__).parent
def read(n):return json.loads((P/n).read_text(encoding='utf-8-sig'))
def det(u,v):return u[0]*v[1]-u[1]*v[0]
def sub(u,v):return (u[0]-v[0],u[1]-v[1])
def eg(a,b):
    if b==0:return abs(a),1 if a>0 else -1,0
    g,x,y=eg(b,a%b);return g,y,x-(a//b)*y
def w(u,v):return max(abs(u),abs(v),abs(u+v))
def perfect(N,a,b):return N%3==0 and a%3 and b%3 and a%3!=b%3
def seam(N,a,b,h):
    # Primitive compatible directions with signed cost <=h have width <=2h.
    for u in range(0,2*h+1):
        for v in range(max(-2*h,-2*h-u),min(2*h,2*h-u)+1):
            if (u,v)<=(0,0) or (u-v)%3 or (a*u+b*v)%N:continue
            z=gcd(u,v);x,y=u//z,v//z
            if N//gcd(N,a*x+b*y)!=z:continue
            _,s,t=eg(x,y);r=-t;n=N//z;k=a*x+b*y;j=a*r+b*s
            # unique gamma=n*(r,s)+t*(x,y) in Lambda
            tau=(-(n*j//gcd(k,N))*pow(k//gcd(k,N),-1,z))%z if z>1 else 0
            gam=(n*r+tau*x,n*s+tau*y)
            assert det((u,v),gam)==N and (a*gam[0]+b*gam[1])%N==0
            eps=(gam[1]-gam[0])%3;assert eps
            if eps==2:eps=-1
            d=max(eps*u,eps*v,-eps*(u+v))
            if d>h:continue
            assert (N-d)%3==0 and N>w(u,v)
            F=[(i*j+l*k)%N for i in range(n-d//z) for l in range(z) if (i*(s-r)+l*(y-x))%3==0]
            assert len(F)==(N-d)//3 and len({(f+t)%N for f in F for t in (0,a,b)})==3*len(F)
            return dict(relation=[u,v],defect=d,witness=F)
    return None
PERM=list(permutations(range(3)))
SIG=[(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)) for p in PERM]
def valid_triple(S,h,N):
    C=[(2*h-x-y,x,y) for x,y in S]
    d=det(sub(S[1],S[0]),sub(S[2],S[0]));assert d%N==0
    # Independent use signed total to fix number of even permutations.
    E=h+d//N;O=h-d//N
    if E<0 or O<0:return False
    # Choose one even count, solve remaining cells by subtracting each forced count.
    eids=[i for i in range(6) if SIG[i]==1];oids=[i for i in range(6) if SIG[i]==-1]
    first=eids[0]
    for t in range(max(0,E-2*h),min(E,min(C[i][PERM[first][i]] for i in range(3)))+1):
        n={first:t}
        for j in oids:
            i=next(i for i in range(3) if PERM[j][i]==PERM[first][i]);n[j]=C[i][PERM[j][i]]-t
        if min(n.values())<0 or sum(n[j] for j in oids)!=O:continue
        for j in eids[1:]:
            k=oids[0];i=next(i for i in range(3) if PERM[j][i]==PERM[k][i]);n[j]=C[i][PERM[j][i]]-n[k]
        if min(n.values())<0 or sum(n[j] for j in eids)!=E:continue
        if all(sum(n[j] for j in range(6) if PERM[j][i]==k)==C[i][k] for i in range(3) for k in range(3)):return True
    return False
def rank2(N,a,b,h):
    m=(N-h)//3;r=(-2*m*(a+b))%N
    # Direct congruence, not modular inverse producer.
    S=[(x,y) for x in range(2*h+1) for y in range(2*h-x+1) if (a*x+b*y)%N==r]
    Q=set(S);R=set();valid=[]
    for i,x in enumerate(S):
        for y in S[i:]:
            z=(2*h-x[0]-y[0],2*h-x[1]-y[1])
            if z<y or z not in Q or not valid_triple((x,y,z),h,N):continue
            valid.append((x,y,z));R.update((x,y,z))
    if len(R)<3:return None
    r0=min(R);D=[sub(x,r0) for x in R]
    g=0
    for i,x in enumerate(D):
        for y in D[:i]:g=gcd(g,det(x,y))
    if g!=N:return None
    # Every participating point belongs to a triple with fixed centroid.
    # Hence their centroid is in relative interior automatically (average all triples).
    return dict(points=sorted(R),triples=valid)
def predict(N,a,b):
    if perfect(N,a,b):
        return dict(m=N//3,method='perfect',checks=0,witness=list(range(0,N,3)))
    for m in range(N//3,-1,-1):
        h=N-3*m
        if 2*h>=N:return dict(m=None,method='outside_small_defect',checks=N//3-m+1)
        s=seam(N,a,b,h)
        if s:return dict(m=m,method='seam',checks=N//3-m+1,witness=s['witness'],relation=s['relation'])
        d=rank2(N,a,b,h)
        if d:return dict(m=m,method='rotation_candidate',checks=N//3-m+1,**d)
    raise AssertionError
def derive(q):
    H={1};todo=[1]
    for t in todo:
        for s in (2,3):
            u=s*t%q
            if u not in H:H.add(u);todo.append(u)
    N=len(H)
    for g in sorted(H):
        log={};x=1
        for j in range(N):
            if x in log:break
            log[x]=j;x=x*g%q
        if len(log)==N:
            assert x==1;return N,(q-1)//N,log[2],log[3],g
    raise AssertionError
def literal(q,g,N,F):
    F=list(F);Y=[pow(g,x,q)*s%q for x in F for s in (1,2,3)]
    assert len(set(Y))==len(Y) and 0 not in Y and all(0<=x<N for x in F)
def character(N,a,b,m):
    for k in range(1,N):
        d=gcd(k,N);n=N//d
        s=[k*x%N//d for x in (a,b,(a-b)%N)]
        width=min(min(x,n-x) for x in s)
        if d*width>=m:return [x for x in range(N) if k*x%N<d*width][:m]
    return None
def main():
    B={r['q']:r for r in read('benchmark-results.json')['rows']}
    E={r['q']:r for r in read('frontier-phase08.json')['exact']}
    phase=read('rotation-law-phase20-results.json');prior={r['q']:r for r in phase['rows']}
    rows=[];standalone=0
    for q,r in E.items():
        N,c,a,b=[B[q][k] for k in ('N','c','log2','log3')]
        z=predict(N,a,b)
        assert z['m'] is None or c*z['m']>=r['exact'],(q,z,r['exact'])
        if z['m'] is not None and c*z['m']==r['exact']:standalone+=1
        assert prior[q]['upper']==r['exact']
        # Existing witness is independent lower certificate for every arithmetic upper.
        w0=r['witness'];o=[x*k%q for x in w0 for k in (1,2,3)]
        assert len(w0)==r['exact'] and len(o)==len(set(o)) and 0 not in o
        rows.append(dict(q=q,N=N,c=c,a=a,b=b,known=r['exact'],standalone=z,combined=prior[q]['upper']))
    # New actual primes only. Try explicit seam/character; bounded independent MILP
    # is only a witness source, never accepted as upper or NO.
    extra=[]
    import numpy as np
    from scipy.optimize import milp,Bounds,LinearConstraint
    from scipy.sparse import coo_matrix
    for q in range(1009,1100):
        if any(q%d==0 for d in range(2,isqrt(q)+1)):continue
        N,c,a,b,g=derive(q);z=predict(N,a,b);m=z['m'];F=z.get('witness');status='UNKNOWN'
        if m is not None:
            if F is None:F=character(N,a,b,m)
            if F is None:
                # independently formulate literal original-resource set packing.
                log={pow(g,i,q):i for i in range(N)}
                rr=[];cc=[]
                for x in range(N):
                    for t in (1,2,3):
                        rr.append(log[t*pow(g,x,q)%q]);cc.append(x)
                mat=coo_matrix((np.ones(len(rr)),(rr,cc)),shape=(N,N)).tocsc()
                cons=[LinearConstraint(mat,0,1),LinearConstraint(np.ones((1,N)),m,m)]
                r=milp(np.zeros(N),integrality=np.ones(N),bounds=Bounds(0,1),constraints=cons,options={'time_limit':1.0})
                if r.x is not None:
                    w0=[i for i,x in enumerate(r.x) if x>0.5]
                    if len(w0)==m and len({t*pow(g,i,q)%q for i in w0 for t in (1,2,3)})==3*m:F=w0
            if F is not None:
                literal(q,g,N,F);assert len(F)==m;status='EXACT'
        extra.append(dict(q=q,N=N,c=c,a=a,b=b,method=z['method'],upper=None if m is None else c*m,status=status,witness=F))
        print('new',q,N,z['method'],status,flush=True)
    data=dict(summary=dict(controls=len(rows),combined_exact=164,standalone_arithmetic_matches=standalone,standalone_checks=sum(r['standalone']['checks'] for r in rows),new_primes=len(extra),new_exact=sum(r['status']=='EXACT' for r in extra),new_unknown=sum(r['status']=='UNKNOWN' for r in extra)),rows=rows,new_primes=extra,inputs={f:sha256((P/f).read_bytes()).hexdigest() for f in ('benchmark-results.json','frontier-phase08.json','rotation-law-phase20-results.json')})
    (P/'independent-phase20-results.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(data['summary'],indent=2))
if __name__=='__main__':main()
