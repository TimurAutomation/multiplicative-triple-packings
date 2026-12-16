"""Phase19 embedded theta law: rank two must contain a theta whose winding vectors
form a basis, because transport slots admit a noncrossing matching on the torus.
All arithmetic certificates produced from N,a,b alone, starting at counting bound.
"""
import json, math, runpy
from pathlib import Path
from hashlib import sha256
P=Path(__file__).parent
T=runpy.run_path(str(P/'phase19-theta.py'))
S=runpy.run_path(str(P/'phase19-theta-slots.py'))
G=runpy.run_path(str(P/'phase18-good-cylinder.py'))
read=T['read'];shell=T['shell'];norm=T['norm'];det=T['det'];even=T['even'];slot_bound=S['slot_bound'];primitive=T['primitive'];cert=G['cert']
def perfect(N,a,b):return N%3==0 and a%3 and b%3 and a%3!=b%3
def directions(N,a,b,H):
    rel=shell(N,a,b,2*H); good=[]
    for u,v in rel:
        if (u,v)<=(0,0) or (u-v)%3 or not primitive(N,a,b,u,v):continue
        cc=cert(N,a,b,u,v,False)
        if cc and N>cc['defect']+2*norm(u,v):good.append(cc)
        else:good.append(dict(relation=[u,v],defect=0,unclassified=True))
    return rel,good
def criterion(N,a,b,H):
    rel,good=directions(N,a,b,H)
    possible=[z for z in good if z['defect']<=H]
    # If all winding directions parallel, they must be good and cost at least d.
    if possible:return dict(h=H,seam=True,seams=possible,excluded=False,pairs=0)
    # A nonplanar homology rank requires intersecting fundamental cycles (theta).
    # In embedded theta any nonzero intersection is exactly +/-1 in H1.
    best=None;bp=None;pairs=0
    for x in rel:
        for y in rel:
            if abs(det(x,y))!=N:continue
            wx=even(norm(*x));wy=even(norm(*y));wz=even(norm(x[0]-y[0],x[1]-y[1]))
            if max(wx,wy,wz)>2*H or wx+wy+wz>4*H+2:continue
            pairs+=1
            v=slot_bound(x,y)
            if best is None or v<best:best,bp=v,(x,y)
    return dict(h=H,seam=False,theta=best,theta_pair=bp,excluded=best is None or best>H,pairs=pairs)
def independent(N,a,b):
    if perfect(N,a,b):
        return dict(upper=N//3,lower=N//3,checks=[],construction='color',exact=True)
    checks=[]
    for m in range(N//3,-1,-1):
        H=N-3*m
        z=criterion(N,a,b,H);checks.append(z)
        if not z['excluded']:break
    else:raise AssertionError
    # Discover an arithmetic seam witness independently, using exactly the target budget.
    candidates=[x for x in z.get('seams',[]) if not x.get('unclassified')]
    best=None
    for x in candidates:
        c=cert(N,a,b,*x['relation'],True)
        if best is None or c['lower']>best['lower']:best=c
    return dict(upper=m,lower=best['lower'] if best else None,construction=best,exact=bool(best and best['lower']==m),checks=checks)
def main():
    B={r['q']:r for r in read('benchmark-results.json')['rows']}
    prev={r['q']:r for r in read('theta-slots-phase19-results.json')['rows']}
    R=read('winding-charge-phase18-results.json')['rows'];out=[];imp=[];independent_exact=0;rank2=[]
    for r in R:
        q=r['q'];N,c,a,b=[B[q][k] for k in ('N','c','log2','log3')]
        z=independent(N,a,b);m=z['upper'];exact=r['exact']
        assert c*m>=exact,(q,m,exact)
        assert z['lower'] is None or c*z['lower']<=exact
        independent_exact+=z['exact']
        upper=min(c*m,prev[q]['upper'])
        if upper<prev[q]['upper']:imp.append((q,prev[q]['upper'],upper,exact))
        h=N-3*exact//c
        if h:
            rel,good=directions(N,a,b,h)
            if not any(t['defect']<=h for t in good):rank2.append(q)
        out.append(dict(q=q,previous_upper=prev[q]['upper'],upper=upper,exact=exact,independent=z))
    data=dict(summary=dict(improvements=imp,controls=len(out),arithmetic_matches=sum(r['upper']==r['exact'] for r in out),counting_only_exact_with_constructed_witness=independent_exact,rank2_unavoidable=rank2,checked_targets=sum(len(r['independent']['checks']) for r in out)),rows=out,inputs={f:sha256((P/f).read_bytes()).hexdigest() for f in ('benchmark-results.json','winding-charge-phase18-results.json','theta-slots-phase19-results.json','phase19-theta.py','phase19-theta-slots.py','phase18-good-cylinder.py')})
    (P/'embedded-theta-phase19-results.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(data['summary'],indent=2))
if __name__=='__main__':main()
