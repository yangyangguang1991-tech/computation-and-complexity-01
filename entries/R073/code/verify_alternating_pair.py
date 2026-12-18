"""Finite exact checks for the relaxed five-column construction.
Python 3.11+, standard library. Analytic inequalities are in the manuscripts.
"""
from fractions import Fraction as F
import json


def verify():
    if not __debug__:
        raise ValueError('Please enable assertions.')
    def polynomial(a):
        return 45*a**3+16*a**2-6*a-2
    l, r = F(1,3), F(9,25)
    for _ in range(90):
        t=(l+r)/2
        if polynomial(t)<0:
            l=t
        else:
            r=t
    assert polynomial(l)<0<polynomial(r)
    coefficients = [50,780,19857,29746,10647,-4380,-3550,-600]
    assert sum(coefficients[4:])>0
    count=0
    for i in range(1001):
        a=F(1,3)+(l-F(1,3))*i/1000
        M=(15*a*a+5*a)/(1+2*a)
        B=M+10*a*a
        y=10*a*a-1+10*a*a/(1+a)-B*a*a/(1+a)**2
        assert y==(45*a**3+18*a*a-3*a-1)/((1+a)*(1+2*a))
        assert 0<y<1 and B/5<1-a*a
        assert (y-1)*(1+a)*(1+2*a)==polynomial(a)
        z=3*a-1
        m0=y*(10-y/(a*a))/15
        assert 30*(1+z)**2*(4+z)**2*(5+2*z)**2*(F(1,6)-m0)==sum(c*z**j for j,c in enumerate(coefficients))
        assert max(m0,y/6,F(1,22))<=F(1,6)<M/10
        assert 3*M/10+F(1,3)<1
        for d in (32,64,256):
            atoms=[(25/B,a,B/5),(1/(a*a)-25/B,a,0),(d-1-1/(a*a),0,0)]
            assert min(row[0] for row in atoms)>0
            vals=[F(0)]*9
            for mass,t,b in atoms:
                v=1-b/(1+t) if t else 0
                w=y if t else 0
                p=t*v+b
                local=(1,t*t,b,b*b,v*v+w,t*v*p+t*t*w,p*p+t*t*w,b*w,v*v*w)
                vals=[x+mass*c for x,c in zip(vals,local)]
            assert vals==[d-1,1,5,B,10,M,3*M,5*y,15*m0]
            count+=1
    return {'status':'pass','arithmetic':'rational','cases':count,
            'root_interval':[str(l),str(r)],'polynomial_coefficients':coefficients,
            'scope':'Five-column relaxation only. Moment sums, endpoint interval, occupation formulas.'}


if __name__=='__main__':
    print(json.dumps(verify(),sort_keys=True,indent=2))
