"""Replay the released exact counts and verify independent small prime cases."""
import argparse, json, runpy
from pathlib import Path
from math import gcd,isqrt
HERE=Path(__file__).resolve().parent
S=runpy.run_path(str(HERE/'phase24-reduced-scalar.py'))
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--census',type=Path,required=True)
    parser.add_argument('--literal-verifier',type=Path,required=True)
    args=parser.parse_args()
    C=json.loads(args.census.read_text(encoding='utf-8'))
    V=runpy.run_path(str(args.literal_verifier))
    sieve=bytearray(b'\x01')*(C['limit']+1)
    sieve[:2]=b'\x00\x00'
    for p in range(2,isqrt(C['limit'])+1):
        if sieve[p]:
            sieve[p*p::p]=b'\x00'*(((C['limit']-p*p)//p)+1)
    assert [r['q'] for r in C['rows']]==[i for i in range(5,len(sieve)) if sieve[i]]
    for r in C['rows']:
        q,N,a,b,c,h=(r[k] for k in ('q','N','a','b','c','h'))
        # Derive coordinates from the prime, not from retained answers.
        cn,ca,cb,cc,g=S['prime_component'](q)
        assert cn==N and cc==c and q-1==c*N,(q,cn,N,cc,c)
        z=S['solve'](cn,ca,cb)
        assert 3*z['m']+h==N and z['m']>=0,(q,z,h)
    for q in (7,13,23,37,43):
        N,a,b,c,g=S['prime_component'](q)
        z=S['solve'](N,a,b,True)
        W=z['witness']
        covered={pow(g,(x+t)%N,q) for x in W for t in (0,a,b)}
        assert len(W)==z['m'] and len(covered)==3*len(W),q
        assert c*z['m']==V['exact'](q),q
    print(json.dumps({'census_exact_rows':len(C['rows']),'census_limit':C['limit'],'prime_coordinates_rederived':len(C['rows']),'literal_independent_cases':[7,13,23,37,43],'constructive_witness_cases':5}))
if __name__=='__main__':main()
