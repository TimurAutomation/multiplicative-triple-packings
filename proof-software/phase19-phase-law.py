"""Phase19 exact phase jumps and parity-aware embedded theta obstruction.
No optimum witness used for candidate directions or exclusion. All known optima
used only as final controls and for separate phase-charge replay.
"""
from pathlib import Path
from itertools import permutations
import math,json,runpy
from hashlib import sha256
P=Path(__file__).parent
T=runpy.run_path(str(P/'phase19-theta.py'))
S=runpy.run_path(str(P/'phase19-theta-slots.py'))
G=runpy.run_path(str(P/'phase18-good-cylinder.py'))
E=runpy.run_path(str(P/'phase19-embedded-theta.py'))
read=T['read'];shell=T['shell'];norm=T['norm'];det=T['det'];even=T['even'];primitive=T['primitive'];cert=G['cert']
A=((0,0),(1,0),(0,1));PERM=list(permutations(A))
def gamma_color(N,a,b,u,v):
    z=math.gcd(u,v);x,y=u//z,v//z
    _,s,r0=G['egcd'](x,y);r=-r0
    k=(a*x+b*y)%N;j=(a*r+b*s)%N;n=N//z
    assert x*s-y*r==1 and N//math.gcd(N,k)==z
    tau=0 if z==1 else (n*j//math.gcd(k,N))*pow(k//math.gcd(k,N),-1,z)%z
    gx,gy=n*r-tau*x,n*s-tau*y
    assert u*gy-v*gx==N and (a*gx+b*gy)%N==0
    return (gy-gx)%3
def directions(N,a,b,H):
    rel=shell(N,a,b,2*H); good=[]
    for u,v in rel:
        if (u,v)<=(0,0) or (u-v)%3 or not primitive(N,a,b,u,v):continue
        eps=gamma_color(N,a,b,u,v)
        assert eps in (1,2)
        eps=1 if eps==1 else -1
        d=max(eps*u,eps*v,-eps*(u+v))
        assert d%3==N%3
        good.append(dict(relation=[u,v],defect=d,charge=eps,width=norm(u,v)))
    return rel,good
def internal(w,odd):
    if w==0 and odd:return 3
    return w+int(w%2!=odd)
def local_feasible(x,y,H):
    """Exact relaxed local theta length budget, including branch slots and parity."""
    scanned=0
    for sgn in (-1,1):
        odd=int(sgn==1); B=2*H-(3 if odd else 2)
        if B<0:continue
        for perm in PERM:
            pts=[(a-sgn*c-u,b-sgn*d-v) for (a,b),(c,d),(u,v) in zip(A,perm,((0,0),x,y))]
            if S['median_cost'](pts)>B:continue
            X=[p[0] for p in pts];Y=[p[1] for p in pts];Z=[a+b for a,b in pts]
            xmin,xmax=max(X)-B,min(X)+B
            ymin,ymax=max(Y)-B,min(Y)+B
            zmin,zmax=max(Z)-B,min(Z)+B
            mx,my=sorted(X)[1],sorted(Y)[1]
            def check(a,b):
                vals=[internal(norm(a-u,b-v),odd) for u,v in pts]
                return vals if sum(vals)<=B else None
            vals=check(mx,my)
            if vals is not None:return dict(branch_type=sgn,slots=perm,translation=[mx,my],internals=vals,scanned=scanned+1)
            for a in range(xmin,xmax+1):
                for b in range(max(ymin,zmin-a),min(ymax,zmax-a)+1):
                    scanned+=1
                    vals=check(a,b)
                    if vals is not None:return dict(branch_type=sgn,slots=perm,translation=[a,b],internals=vals,scanned=scanned)
    return None
def criterion(N,a,b,H):
    rel,good=directions(N,a,b,H)
    possible=[z for z in good if z['defect']<=H]
    if possible:return dict(h=H,seam=True,seams=possible,excluded=False,pairs=0,exact_local_checks=0)
    pairs=0;local=0
    for x in rel:
        for y in rel:
            if abs(det(x,y))!=N:continue
            wx=even(norm(*x));wy=even(norm(*y));wz=even(norm(x[0]-y[0],x[1]-y[1]))
            if max(wx,wy,wz)>2*H or wx+wy+wz>4*H+2:continue
            pairs+=1
            if S['slot_bound'](x,y)>H:continue
            local+=1
            k=local_feasible(x,y,H)
            if k:return dict(h=H,seam=False,theta_pair=[x,y],local=k,excluded=False,pairs=pairs,exact_local_checks=local)
    return dict(h=H,seam=False,excluded=True,pairs=pairs,exact_local_checks=local)
def main():
    B={r['q']:r for r in read('benchmark-results.json')['rows']}
    C={r['q']:r for r in read('embedded-contours-phase19-results.json')['rows']}
    prev=read('embedded-theta-phase19-results.json')['rows']
    out=[];imp=[];rank2=[];charge=0;phase_rows=0
    for r in prev:
        q=r['q'];N,c,a,b=[B[q][k] for k in ('N','c','log2','log3')]
        exact=r['exact'];h=N-3*exact//c
        comps=C[q]['components']
        if h and not any(z['rank']==2 for z in comps):
            lam=comps[0]['lambda_'];assert all(z['lambda_']==lam for z in comps)
            eps=gamma_color(N,a,b,*lam)
            assert sum(z['jump'] for z in comps)%3==eps,(q,eps,comps)
            d=max((1 if eps==1 else -1)*lam[0],(1 if eps==1 else -1)*lam[1],-(1 if eps==1 else -1)*sum(lam))
            assert sum(z['phase_cost'] for z in comps)>=d and h>=d
            charge+=len(comps);phase_rows+=1
        if h:
            rel,good=directions(N,a,b,h)
            if not any(z['defect']<=h for z in good):rank2.append(q)
        upper=r['upper']//c;checks=[]
        if N-3*upper or not E['perfect'](N,a,b):
            for m in range(upper,0,-1):
                H=N-3*m
                if H>=N/2:break # no need to evaluate large budgets
                k=criterion(N,a,b,H);k['target']=m;checks.append(k)
                if not k['excluded']:break
                upper=m-1
        assert c*upper>=exact,(q,c*upper,exact)
        if c*upper<r['upper']:imp.append((q,r['upper'],c*upper,exact))
        out.append(dict(q=q,previous_upper=r['upper'],upper=c*upper,exact=exact,checks=checks))
    data=dict(summary=dict(improvements=imp,controls=len(out),arithmetic_matches=sum(r['upper']==r['exact'] for r in out),rank2_unavoidable=rank2,phase_jump_controls=charge,phase_rows=phase_rows,exact_local_checks=sum(z['exact_local_checks'] for r in out for z in r['checks'])),rows=out,inputs={f:sha256((P/f).read_bytes()).hexdigest() for f in ('benchmark-results.json','embedded-contours-phase19-results.json','embedded-theta-phase19-results.json','phase19-embedded-contours.py','phase19-theta-slots.py','phase19-embedded-theta.py','phase18-good-cylinder.py','phase19-theta.py')})
    (P/'phase-law-phase19-results.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(data['summary'],indent=2))
if __name__=='__main__':main()
