"""Phase19 branch-slot geometric median strengthening.
Uses only N,a,b and certified upper target; exact integer necessary condition.
"""
from pathlib import Path
from itertools import permutations
import math,json,runpy
from hashlib import sha256
P=Path(__file__).parent
T=runpy.run_path(str(P/'phase19-theta.py'))
read=T['read'];shell=T['shell'];norm=T['norm'];det=T['det'];even=T['even'];compute=T['compute']
A=((0,0),(1,0),(0,1))
PERM=list(permutations(A))
def median_cost(points):
    X=sorted(x for x,y in points);Y=sorted(y for x,y in points);Z=sorted(x+y for x,y in points)
    s=X[-1]-X[0]+Y[-1]-Y[0]+Z[-1]-Z[0]+abs(X[1]+Y[1]-Z[1])
    assert s%2==0
    return s//2
def slot_bound(x,y):
    # WLOG branch 1 V (+ slots); branch 2 either U (- slots) or V (+ slots).
    # If both branches U, inversion of all lifts changes signs, covered by full relation enumeration.
    best=10**9
    for sgn in (-1,1):
        for perm in PERM:
            pts=[(a-sgn*c-u,b-sgn*d-v) for (a,b),(c,d),(u,v) in zip(A,perm,((0,0),x,y))]
            k=median_cost(pts)
            # internal vertices parity: opposite branches even per path; same odd.
            if sgn==-1:
                h=1+(k+1)//2
            else:
                k=max(k,3);k+=1-k%2
                h=(k+3)//2
            best=min(best,h)
    return best
def strong(N,a,b,H):
    t=compute(N,a,b,H)
    seam=any(z['defect']<=H for z in t['good'])
    dis=t['disjoint_vertices'] is not None and t['disjoint_vertices']<=2*H
    if seam or dis:return dict(seam=seam,disjoint=dis,theta=None,excluded=False,checked_pairs=0)
    rel=shell(N,a,b,2*H)
    best=None;bp=None;checks=0
    for x in rel:
        for y in rel:
            if not det(x,y):continue
            wz=even(norm(x[0]-y[0],x[1]-y[1]))
            wx=even(norm(*x));wy=even(norm(*y))
            if wz>2*H or wx+wy+wz>4*H+2:continue
            checks+=1
            v=slot_bound(x,y)
            if best is None or v<best:best,bp=v,(x,y)
    return dict(seam=False,disjoint=False,theta=best,theta_pair=bp,excluded=best is None or best>H,checked_pairs=checks)
def main():
    B={r['q']:r for r in read('benchmark-results.json')['rows']}
    old={r['q']:r for r in read('winding-charge-phase18-results.json')['rows']}
    R=read('theta-phase19-results.json')['rows'];out=[];imp=[]
    for r in R:
        q=r['q'];N,c,a,b=[B[q][k] for k in ('N','c','log2','log3')]
        upper=r['upper']//c;checks=[]
        if N-3*upper:
            for m in range(upper,0,-1):
                h=N-3*m;z=strong(N,a,b,h);z.update(target=m,h=h);checks.append(z)
                if not z['excluded']:break
                upper=m-1
        exact=old[q]['exact']
        assert c*upper>=exact,(q,c*upper,exact)
        if c*upper<r['upper']:imp.append((q,r['upper'],c*upper,exact))
        out.append(dict(q=q,previous_upper=r['upper'],upper=c*upper,exact=exact,checks=checks))
    data=dict(summary=dict(improvements=imp,controls=len(out),pairs=sum(z['checked_pairs'] for r in out for z in r['checks']),arithmetic_matches=sum(r['upper']==r['exact'] for r in out)),rows=out,inputs={f:sha256((P/f).read_bytes()).hexdigest() for f in ('benchmark-results.json','winding-charge-phase18-results.json','theta-phase19-results.json','phase19-theta.py')})
    (P/'theta-slots-phase19-results.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(data['summary'],indent=2))
if __name__=='__main__':main()
