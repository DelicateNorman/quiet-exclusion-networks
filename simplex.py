"""Exact simplex integration. Build each triangle from vertices and invert the affine map."""
import json,math
from fractions import Fraction
from pathlib import Path
from decimal import Decimal as R, getcontext
getcontext().prec=64
d=10**10
def recompute(path):
    J=json.load(open(path))
    P,S=J['primal'],J['stream']
    n=len(P)-1
    m=len(S)-1
    energies=[sum((P[i+1][j]-P[i][j])**2 for i in range(n)) for j in range(n+1)]
    T=sum(P[i][i] for i in range(n+1))
    lower=Fraction(T*T,n**3*max(energies))
    a=[]
    for j in range(m):
        val=0
        for i in range(m):
            for b in [(1,0),(0,1)]:
                verts=((0,0),b,(1,1))
                f,g,h=[S[i+x][j+y] for x,y in verts]
                # linear form B dx + C dy. Cramer rule in local cell units
                C=(b[0]*(h-f)-(g-f))//(b[0]-b[1])
                indicator=int(sum(i+x-j-y for x,y in verts)<0)
                z=[(indicator*m-(j+y))*d+m*m*C for x,y in verts]
                val+=sum(z)**2+sum(v*v for v in z)
        a.append(Fraction(val,24*m*(m*d)**2))
    jensen=(sum((R(t.numerator)/t.denominator).sqrt() for t in a)/m)**2
    upper=Fraction(sum(1+math.isqrt(t.numerator*d*d//t.denominator) for t in a)**2,(d*m)**2)
    print(lower,upper,jensen,sep='\n')
    expected=Path('output.txt').read_text().splitlines()
    assert lower==Fraction(expected[0].split()[1])
    assert upper==Fraction(expected[1].split()[1])
    assert R(upper.numerator)/upper.denominator>jensen>R('0.15192271')
    assert lower>Fraction(15176834,10**8) and upper<Fraction(15192272,10**8)
recompute('trial.json')
