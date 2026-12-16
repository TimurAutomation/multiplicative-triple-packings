"""Phase18 good-cylinder seam: exact arbitrary torsion law, integer relation minimization.
Uses retained benchmark for actual cyclic log data, no search over packings.
"""
import json, math
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
P=Path(__file__).parent
def read(n):return json.loads((P/n).read_text(encoding='utf-8-sig'))
def egcd(a,b):
    if b==0:return abs(a), (1 if a>0 else -1),0
    g,x,y=egcd(b,a%b);return g,y,x-(a//b)*y
def kval(u,v):return max(2*u+v,-u-2*v,v-u)
def forms(u,v):return (2*u+v,-u-2*v,v-u)
def kmin(u,v,gx,gy):
    L=forms(u,v); G=forms(gx,gy); ts={0}
    for i in range(3):
        for j in range(i):
            if L[i]!=L[j]:
                t=Fraction(G[j]-G[i],L[i]-L[j])
                f=t.numerator//t.denominator
                ts.update((f,f+1))
    return min((kval(gx+t*u,gy+t*v),t) for t in ts)
def cert(N,a,b,u,v,construct=True):
    z=math.gcd(u,v);x,y=u//z,v//z
    k=(a*x+b*y)%N
    if N//math.gcd(N,k)!=z:return None
    _,s,r0=egcd(x,y);r=-r0
    assert x*s-y*r==1
    n=N//z; w=max(abs(x),abs(y),abs(x+y))
    if n<=w:return None
    j=(a*r+b*s)%N
    assert (n*j)%math.gcd(k,N)==0
    tau=0 if z==1 else (n*j//math.gcd(k,N))*pow(k//math.gcd(k,N),-1,z)%z
    gx,gy=n*r-tau*x,n*s-tau*y
    assert (a*gx+b*gy)%N==0 and u*gy-v*gx==N
    c=(gy-gx)%3
    if c==0:return None
    sign=1 if c==1 else -1
    d=max(sign*u,sign*v,-sign*(u+v)); cut=d//z
    assert cut*z==d and (N-d)%3==0 and 0<cut<=w
    K,t=kmin(u,v,sign*gx,sign*gy)
    assert K%3==1 and K*d>=N
    assert K==min(kval(sign*gx+i*u,sign*gy+i*v) for i in range(t-4,t+5))
    # exact count when remaining row interval has full colors
    m=(N-d)//3
    out=dict(relation=[u,v],torsion=z,rows=n,width=w,twist=tau,charge=c,cut=cut,defect=d,lower=m,K=K,chain_relation=[sign*gx+t*u,sign*gy+t*v],exact=N>(d-3)*K,threshold=N>(d-3)*d*w*z//3 if False else N*3>(d-3)*d*z*w)
    # uniform bound K<=N/d+hex(lambda), exact integer test
    assert K*d<=N+d*z*w
    if construct:
        S={(i*j+t0*k)%N for i in range(n-cut) for t0 in range(z) if (i*(s-r)+t0*(y-x))%3==0}
        assert len(S)==m
        outputs=[(p+h)%N for p in S for h in (0,a,b)]
        assert len(set(outputs))==3*m
        out['witness']=sorted(S)
    return out
def main():
    B={r['q']:r for r in read('benchmark-results.json')['rows']}
    R=read('two-run-cover-phase17-results.json')['rows']
    rows=[];controls=0;torsion=0;exact_rel=0;exact_torsion=0;thresholds=0;new=[]
    for rr in R:
        q=rr['q']; N,c,a,b=[B[q][k] for k in ('N','c','log2','log3')]
        low=rr['exact']//c; upper=rr['new_upper']//c
        # The retained exact witness supplies an existing lower bound, not an upper proof.
        h=N-3*low
        if h==0:
            rows.append(dict(q=q,previous_upper=rr['new_upper'],new_upper=rr['new_upper'],exact=rr['exact'],certs=[]));continue
        certs=[];best=upper
        for u in range(-2*h,2*h+1):
            for v in range(-2*h,2*h+1):
                if (u,v)<=(0,0) or (u-v)%3 or (a*u+b*v)%N or max(abs(u),abs(v),abs(u+v))>2*h:continue
                rec=cert(N,a,b,u,v,False)
                if rec is None or rec['defect']>h:continue
                rec=cert(N,a,b,u,v,True)
                controls+=1;torsion+=rec['torsion']>1; thresholds+=rec['threshold']
                assert rec['lower']<=low
                if rec['exact']:
                    assert rec['lower']==low,(q,rec,low)
                    exact_rel+=1; exact_torsion+=rec['torsion']>1
                    best=min(best,rec['lower'])
                certs.append(rec)
        if best<upper:new.append((q,c*upper,c*best,rr['exact']))
        rows.append(dict(q=q,previous_upper=c*upper,new_upper=c*best,exact=rr['exact'],certs=certs))
    out=dict(summary=dict(controls=controls,torsion=torsion,exact_relations=exact_rel,exact_torsion=exact_torsion,uniform_thresholds=thresholds,exact_primes=sum(any(c['exact'] for c in r['certs']) for r in rows),new_upper_improvements=new,arithmetic_matches=sum(r['new_upper']==r['exact'] for r in rows)),rows=rows,inputs={f:sha256((P/f).read_bytes()).hexdigest() for f in ('benchmark-results.json','two-run-cover-phase17-results.json')})
    (P/'good-cylinder-phase18-results.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(out['summary'],indent=2))
if __name__=='__main__':main()
