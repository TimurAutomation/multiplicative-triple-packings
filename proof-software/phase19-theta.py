"""Phase19 topology-only independent direction and theta lower bound.
No stored optimum or witness used to produce certificates.
"""
from pathlib import Path
import math,json,runpy
from hashlib import sha256
P=Path(__file__).parent
G=runpy.run_path(str(P/'phase18-good-cylinder.py'))
cert=G['cert']
def read(n):return json.loads((P/n).read_text(encoding='utf-8-sig'))
def norm(x,y):return max(abs(x),abs(y),abs(x+y))
def shell(N,a,b,R):
    return [(u,v) for u in range(-R,R+1) for v in range(max(-R,-R-u),min(R,R-u)+1) if (u or v) and (a*u+b*v)%N==0]
def primitive(N,a,b,u,v):
    z=math.gcd(u,v)
    return N//math.gcd(N,a*(u//z)+b*(v//z))==z
def even(n):return n+(n%2)
def det(x,y):return x[0]*y[1]-x[1]*y[0]
def compute(N,a,b,H):
    # To reject h<=H, only primitive-in-Lambda directions w<=2H and simple cycle displacements <=2H matter.
    rel=shell(N,a,b,2*H)
    good=[]
    for u,v in rel:
        if (u,v)<=(0,0) or (u-v)%3 or not primitive(N,a,b,u,v):continue
        cc=cert(N,a,b,u,v,False)
        if cc and N>cc['defect']+2*norm(u,v):good.append(cc)
        else:good.append(dict(relation=[u,v],defect=0,unclassified=True))
    min_theta=None;pair=None;min_disjoint=None;dpair=None
    for i,x in enumerate(rel):
        wx=even(norm(*x))
        for y in rel[:i]:
            if not det(x,y):continue
            wy=even(norm(*y))
            dz=norm(x[0]-y[0],x[1]-y[1])
            if dz<=2*H:
                wz=even(dz); cost=max((wx+wy+wz)//2-1,wx,wy,wz)
                # vertex count in theta >= number edges-1, and >= each cycle length
                if min_theta is None or cost<min_theta:min_theta,pair=cost,(x,y)
            cost=wx+wy
            if min_disjoint is None or cost<min_disjoint:min_disjoint,dpair=cost,(x,y)
    # If theta costs >2H or absent, rank2 impossible up to H; same for disjoint.
    return dict(H=H,relations=len(rel),good=good,theta_vertices=min_theta,theta_pair=pair,disjoint_vertices=min_disjoint,disjoint_pair=dpair)
def main():
    B={r['q']:r for r in read('benchmark-results.json')['rows']}
    W=read('winding-charge-phase18-results.json')['rows'];out=[];improvements=[]
    for r in W:
        q=r['q']; N,c,a,b=[B[q][k] for k in ('N','c','log2','log3')]
        upper=r['new_upper']//c; lower=0
        # The certified upper bound is input, known exact only checked AFTER computation.
        if N-3*upper==0:out.append(dict(q=q,previous_upper=r['new_upper'],upper=r['new_upper'],checks=[]));continue
        checks=[]
        # Compute candidate obstruction for a target h, then only advance if ruled out.
        for m in range(upper,0,-1):
            h=N-3*m
            t=compute(N,a,b,h)
            seam=any(z['defect']<=h for z in t['good'])
            theta=t['theta_vertices'] is not None and t['theta_vertices']<=2*h
            dis=t['disjoint_vertices'] is not None and t['disjoint_vertices']<=2*h
            t.update(target=m,seam_possible=seam,theta_possible=theta,disjoint_possible=dis,excluded=not(seam or theta or dis))
            checks.append(t)
            if not t['excluded']:break
            upper=m-1
        assert c*upper>=r['exact'],(q,upper,r['exact'])
        if c*upper<r['new_upper']:improvements.append((q,r['new_upper'],c*upper,r['exact']))
        out.append(dict(q=q,previous_upper=r['new_upper'],upper=c*upper,exact=r['exact'],checks=checks))
    data=dict(summary=dict(improvements=improvements,controls=len(out),arithmetic_matches=sum(r['upper']==next(t['exact'] for t in W if t['q']==r['q']) for r in out)),rows=out,inputs={f:sha256((P/f).read_bytes()).hexdigest() for f in ('benchmark-results.json','winding-charge-phase18-results.json','phase18-good-cylinder.py')})
    (P/'theta-phase19-results.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(data['summary'],indent=2))
if __name__=='__main__':main()
