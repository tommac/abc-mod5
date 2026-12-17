"""Selected exact checks for the full level-five family. Python 3.9+."""
from fractions import Fraction as F
from math import gcd

if not __debug__:
    raise RuntimeError("Run without optimization.")


def val(n, p):
    assert n
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def model(b):
    return (1-b,-b,-b,-5*b**3-10*b*b+5*b,-b**5-10*b**4+5*b**3-15*b*b+b)


def invariants(a):
    a1,a2,a3,a4,a6 = a
    b2,b4,b6 = a1*a1+4*a2, 2*a4+a1*a3, a3*a3+4*a6
    b8 = a1*a1*a6+4*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4
    c4 = b2*b2-24*b4
    c6 = -b2**3+36*b2*b4-216*b6
    disc = -b2*b2*b8-8*b4**3-27*b6*b6+9*b2*b4*b6
    return b2,b4,b6,b8,c4,c6,disc


def section(t):
    b = -t**5
    a1,a2,a3,a4,a6 = model(b)
    b2,b4,b6,b8,c4,c6,disc = invariants(model(b))
    x = t**8-t**7+2*t**6+2*t**5+5*t**4+3*t**3+2*t**2+t
    minus,plus = t**4-3*t**3+4*t**2-2*t+1, t**4+2*t**3+4*t**2+3*t+1
    ell = t*minus*plus**2
    assert (t*t+t-1)*minus*plus == t**10+11*t**5-1
    assert (a1*x+a3)**2+4*(x**3+a2*x*x+a4*x+a6)==ell**2
    phi3 = 3*x**4+b2*x**3+3*b4*x*x+3*b6*x+b8
    d4 = (2*x**6+b2*x**5+5*b4*x**4+10*b6*x**3+10*b8*x*x
          +(b2*b8-b4*b6)*x+b4*b8-b6**2)
    assert d4*ell**4 == phi3**3


def identities():
    # In b every identity here has degree at most 12. The two pairs
    # of nonzero points of the Tate kernel have x-coordinates 0 and b.
    for b in range(13):
        b2,b4,b6 = invariants((1-b,-b,-b,0,0))[:3]
        total = weighted = 0
        for x in (0,b):
            t = 6*x*x+b2*x+b4
            u = 4*x**3+b2*x*x+2*b4*x+b6
            total += t
            weighted += u+x*t
        assert model(b)[3:]==(-5*total,-b2*total-7*weighted)
        c4,c6,disc = invariants(model(b))[4:]
        assert c4==b**4+228*b**3+494*b*b-228*b+1
        assert disc==b*(b*b-11*b-1)**5
        assert c4-3125*b*b==(b*b-11*b-1)*(b*b+239*b-1)
    # The substituted b_i have degree at most 5i, X degree 8, L degree
    # 13. Thus deg(P3)<=40, deg(D4)<=60, deg(psi5)<=120.
    for t in range(121):
        section(t)
    print("Quotient, invariants, cusp factors and section identities passed by interpolation.")


identities()


def pull(z):
    return -(z*z+1)**4 / (8*z*(z-1)*(z+1)*(z**4-2*z**3-6*z*z+2*z+1))


def tower():
    # Rational composition: cross-products have degree at most 16.
    for i in range(2,19):
        z = F(i)
        v = 2*(1-z*z)/z
        u = (20-(v+2)**2)/(4*v)
        assert -((u+1)**2+4)/(4*u)==pull(z)
    # Branch identities after clearing denominators, degree <=4.
    for x in range(5):
        n,d = -((x+1)**2+4),4*x
        assert n*n+n*d-d*d==(x*x-5)**2
        n,d = 20-(x+2)**2,4*x
        assert n*n+2*n*d+5*d*d==(x*x+16)**2
        assert (2*(1-x*x))**2+16*x*x==4*(x*x+1)**2
    # The two quartics modulo two have no factor of degree one or two.
    for f in [0b11001,0b10011]:
        for g in [0b10,0b11,0b111]:
            r = f
            while r.bit_length()>=g.bit_length():
                r ^= g << (r.bit_length()-g.bit_length())
            assert r
    assert 8*12-(2*8-2)==82 and (48//8)%4!=0
    print("Tower composition, branch identities, quartic irreducibility and degree arithmetic passed.")


def examples():
    count = tested = 0
    for c in range(2,51):
        for a in range(1,c//2+1):
            if gcd(a,c)>1:
                continue
            b,n = c-a,20
            t = pull(F(a,c)**n)
            assert t>1 and t.denominator%10==0
            for p in (3,5,7,11,13,17,19,23,29,31,37,41,43,47):
                if a*b*c%p:
                    continue
                expected = val(b,p)+val(n,p) if b%p==0 else n*val(a*c,p)
                assert val(t.denominator,p)==expected
                tested += 1
            count += 1
    print(f"Checked {count} parameters and {tested} odd input-prime pole valuations.")


tower()
examples()
