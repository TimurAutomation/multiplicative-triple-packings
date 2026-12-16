"""Phase21: closed six-count formula, monotone arithmetic upper and small certificates.
No stored optimum passed to predictor; actual literal witnesses checked afterward."""
from pathlib import Path
from itertools import permutations
from math import gcd
from hashlib import sha256
import json,runpy
P=Path(__file__).parent
A=runpy.run_path(str(P/'phase20-independent.py'))
G=runpy.run_path(str(P/'phase20-matching-polygon.py'))
read=A['read'];det=A['det'];sub=A['sub']
PERM=list(permutations(range(3)))
SIG=[(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)) for p in PERM]
def counts(S,h,N):
    C=[(2*h-x-y,x,y) for x,y in S]
    d=det(sub(S[1],S[0]),sub(S[2],S[0]))
    assert d%N==0
    d//=N
    v=[sum(C[i][p[i]] for i in range(3))-h+s*d for p,s in zip(PERM,SIG)]
    if min(v)<0 or any(x%3 for x in v):return None
    n=[x//3 for x in v]
    assert sum(n)==2*h and sum(x*s for x,s in zip(n,SIG))==2*d
    assert all(sum(x for x,p in zip(n,PERM) if p[i]==k)==C[i][k] for i in range(3) for k in range(3))
    return n,d
def threshold(N,a,b,l,m):
    """Minimum h>=0 in residue N mod3 for this exact oriented pair of differences.
    None when residue coset or six integrality congruences fail."""
    z=(2*N-l[0]-m[0],2*N-l[1]-m[1])
    if z[0]%3 or z[1]%3 or (a*(z[0]//3)+b*(z[1]//3))%N:return None
    D=det(l,m);assert D%N==0;D//=N
    R=[(-l[0]-m[0],-l[1]-m[1]),(2*l[0]-m[0],2*l[1]-m[1]),(2*m[0]-l[0],2*m[1]-l[1])]
    B=[(-x-y,x,y) for x,y in R]
    T=[]
    for p,s in zip(PERM,SIG):
        k=sum(B[i][p[i]] for i in range(3));assert k%3==0
        T.append(-k//3-s*D)
    if any((N-t)%3 for t in T):return None
    h=max(0,max(T));h+=(N-h)%3
    return h
def rank2(N,a,b,h):
    S=G['points'](N,a,b,h);Q=set(S);R={};valid=0;basis=None
    for i,x in enumerate(S):
        for y in S[i:]:
            z=(2*h-x[0]-y[0],2*h-x[1]-y[1])
            if z<y or z not in Q:continue
            t=counts((x,y,z),h,N)
            assert (t is not None)==A['valid_triple']((x,y,z),h,N)
            if t is None:continue
            n,d=t;valid+=1
            L,M=sub(y,x),sub(z,x)
            th=threshold(N,a,b,L,M);assert th is not None and th<=h
            if abs(d)==1:
                return dict(points=len(S),valid_triples_checked=valid,basis=True,certificate=[dict(S=[x,y,z],counts=n,index=d,threshold=th)])
            rec=dict(S=[x,y,z],counts=n,index=d,threshold=th)
            for u in (x,y,z):R[u]=rec
    if len(R)<3:return None
    p=min(R);vs=[sub(x,p) for x in R]
    keys=list(R);g=0;chosen=[]
    # gcd over all pairs: each strict drop has factor >=2 after first nonzero.
    for i,u in enumerate(vs):
        for j,v in enumerate(vs[:i]):
            dd=abs(det(u,v));g0=gcd(g,dd)
            if g0!=g:
                chosen.extend((keys[i],keys[j]));g=g0
                if g==N:
                    U=[p]+chosen
                    cert=[]
                    for x in U:
                        if R[x] not in cert:cert.append(R[x])
                    return dict(points=len(S),valid_triples_checked=valid,basis=False,certificate=cert)
    return None
def check(N,a,b,h):
    if 2*h>=N:return dict(method='fallback')
    s=A['seam'](N,a,b,h)
    if s:return dict(method='seam',**s)
    z=rank2(N,a,b,h)
    return dict(method='rotation_candidate',**z) if z else None
def predict(N,a,b):
    if A['perfect'](N,a,b):
        return dict(m=N//3,method='perfect',checks=0,witness=list(range(0,N,3)))
    h0=N%3;last=-1;i=0;checks=0;history=[]
    while True:
        h=h0+3*i
        z=check(N,a,b,h);checks+=1;history.append([h,z is not None])
        if z:break
        last=i;i=1 if i==0 else i*2
    hi=i;lo=last
    while hi-lo>1:
        mid=(lo+hi)//2
        k=check(N,a,b,h0+3*mid);checks+=1;history.append([h0+3*mid,k is not None])
        if k:hi,z=mid,k
        else:lo=mid
    h=h0+3*hi
    if z['method']=='fallback':return dict(m=None,method='fallback',checks=checks,history=history)
    return dict(m=(N-h)//3,h=h,checks=checks,history=history,**z)
def main():
    B={r['q']:r for r in read('benchmark-results.json')['rows']}
    E={r['q']:r for r in read('frontier-phase08.json')['exact']}
    R=read('phase20-closeout-results.json')
    old=[];new=[];shapes=[]
    for q,r in sorted(E.items()):
        N,c,a,b=[B[q][k] for k in ('N','c','log2','log3')]
        z=predict(N,a,b);assert z['m']*c==r['exact']
        old.append(dict(q=q,N=N,c=c,a=a,b=b,exact=r['exact'],**z))
    for r in R['new']:
        q=r['q'];N,c,a,b,g=A['derive'](q);z=predict(N,a,b)
        assert z['m']*c==r['exact']
        new.append(dict(q=q,N=N,c=c,a=a,b=b,exact=r['exact'],**z))
    for r in read('phase21-sufficiency-falsification.json')['rows']:
        q,N,a,b=[r[k] for k in ('q','N','a','b')]
        z=predict(N,a,b);assert z['m']==r['target'] and r['status']=='YES'
        shapes.append(dict(q=q,N=N,a=a,b=b,**z))
    allr=old+new+shapes;rr=[r for r in allr if r['method']=='rotation_candidate']
    d=dict(summary=dict(old=len(old),new=len(new),rank2_shape_controls=len(shapes),all_rank2=len(rr),
        all_single_basis=sum(r['basis'] for r in rr),max_certificate_triples=max(len(r['certificate']) for r in rr),
        old_target_checks=sum(r['checks'] for r in old),new_target_checks=sum(r['checks'] for r in new),
        prior_old_target_checks=1088),
        old=old,new=new,shapes=shapes,inputs={f:sha256((P/f).read_bytes()).hexdigest() for f in ('phase20-independent.py','phase20-matching-polygon.py','benchmark-results.json','frontier-phase08.json','phase20-closeout-results.json','phase21-sufficiency-falsification.json')})
    (P/'phase21-compressed-bound-results.json').write_text(json.dumps(d,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(d['summary'],indent=2))
if __name__=='__main__':main()
