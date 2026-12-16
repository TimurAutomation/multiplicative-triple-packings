"""Phase20: matching-displacement polygon and triple-decomposition obstruction.
All targets determined by previous certified bounds, not retained optimum.
"""
from pathlib import Path
import math,json,runpy
from hashlib import sha256
from itertools import combinations
P=Path(__file__).parent
L=runpy.run_path(str(P/'phase19-phase-law.py'))
read=L['read'];det=L['det']
def points(N,a,b,H):
    m=(N-H)//3;res=(-2*m*(a+b))%N
    g=math.gcd(b,N);n=N//g
    inv=pow(b//g,-1,n) if n>1 else 0
    S=[]
    for i in range(2*H+1):
        r=(res-a*i)%N
        if r%g:continue
        j0=(r//g*inv)%n if n>1 else 0
        S.extend((i,j) for j in range(j0,2*H-i+1,n))
    return S
def hull(P):
    S=sorted(set(P))
    if len(S)<2:return S
    def cross(a,b,c):return det((b[0]-a[0],b[1]-a[1]),(c[0]-a[0],c[1]-a[1]))
    lo=[];hi=[]
    for x in S:
        while len(lo)>=2 and cross(lo[-2],lo[-1],x)<=0:lo.pop()
        lo.append(x)
    for x in reversed(S):
        while len(hi)>=2 and cross(hi[-2],hi[-1],x)<=0:hi.pop()
        hi.append(x)
    return lo[:-1]+hi[:-1]
def interior(Q,H):
    return len(Q)>=3 and all(det((y[0]-x[0],y[1]-x[1]),(2*H-3*x[0],2*H-3*x[1]))>0 for x,y in zip(Q,Q[1:]+Q[:1]))
def index(S,N):
    if len(S)<3:return 0
    x=S[0];V=[(y[0]-x[0],y[1]-x[1]) for y in S[1:]]
    d=0
    for i,u in enumerate(V):
        for v in V[:i]:
            d=math.gcd(d,det(u,v))
            if d==N:return 1
    assert d%N==0
    return d//N
def test(N,a,b,H):
    S=points(N,a,b,H);Q=set(S);R=set();triples=0
    for i,x in enumerate(S):
        for y in S[i:]:
            z=(2*H-x[0]-y[0],2*H-x[1]-y[1])
            if z in Q:R.update((x,y,z));triples+=1
    R=sorted(R);C=hull(R)
    ok=interior(C,H);idx=index(R,N) if ok else 0
    # In any graph of rank two the displacement image of perfect matching differences
    # generates Lambda, and uniform 1/3 is strictly interior in its image.
    return dict(points=len(S),participating=len(R),triples=triples,hull=C,index=idx,rank2_possible=ok and idx==1)
def main():
    B={r['q']:r for r in read('benchmark-results.json')['rows']}
    prev=read('phase-law-phase19-results.json')['rows'];out=[];imp=[];rankchecks=0;reason={}
    for r in prev:
        q=r['q'];N,c,a,b=[B[q][k] for k in ('N','c','log2','log3')]
        upper=r['upper']//c;checks=[]
        if not L['E']['perfect'](N,a,b):
            for m in range(upper,0,-1):
                H=N-3*m
                if H>=N/2:break
                _,good=L['directions'](N,a,b,H)
                seam=any(z['defect']<=H for z in good)
                z=test(N,a,b,H);rankchecks+=1
                exclude=not seam and not z['rank2_possible']
                z.update(h=H,target=m,seam=seam,excluded=exclude);checks.append(z)
                if not exclude:break
                upper=m-1
        exact=r['exact'];assert c*upper>=exact,(q,c*upper,exact,checks)
        if c*upper<r['upper']:imp.append((q,r['upper'],c*upper,exact))
        out.append(dict(q=q,previous_upper=r['upper'],upper=c*upper,exact=exact,checks=checks))
    data=dict(summary=dict(controls=len(out),rankchecks=rankchecks,improvements=imp,arithmetic_matches=sum(r['upper']==r['exact'] for r in out)),rows=out,inputs={f:sha256((P/f).read_bytes()).hexdigest() for f in ('benchmark-results.json','phase-law-phase19-results.json','phase19-phase-law.py')})
    (P/'matching-polygon-phase20-results.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(data['summary'],indent=2))
if __name__=='__main__':main()
