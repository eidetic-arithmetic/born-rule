"""Integer and rational certificates for the three lattice sums and thresholds."""
from fractions import Fraction as F
from math import isqrt
from itertools import product

from winding_pressure import X, Y, U, V, F as FIBRE, W, Z as Z_LENGTH, VOLUME


def fitted_exterior():
    # The fitted short spacings are orthogonal within each fixed long layer.
    assert X > 1682000 and min(X, Y) / 2 > 4000
    assert all(length / 2 > bound for length, bound in
               zip((U, V, Z_LENGTH), (92, 61, 98)))
    assert F("4.5e20") < VOLUME < F("4.505e20")
    assert F("1.005")**4 < F("1.01")**3
    # 32 lifted spheres, quotient of order 16. Use pi < 3.1416.
    area = 2 * (8 * F("3.1416")**2 / 3) * 16**4 * FIBRE * W
    assert area < F("4e11")
    assert area * F("1.005") < F("4.03e11")
    pi_lo = F("3.141592653589793238462643383279")
    lmbda_lo = 32 * (2 * pi_lo)**3 / (X * Y * U * V * Z_LENGTH)
    assert lmbda_lo > F("1.2768e-13")
    assert F("6.88e-17") < F("8.4e-9")**2
    assert 4*FIBRE/(X*Y) + F(".008") * F("8.4e-9") < F("3.61e-7")
    print("Reference volume and cut area bound", float(VOLUME), float(area*F("1.005")))



def root_floor(n, exponent):
    lo, hi = 0, 1 << ((n.bit_length() + exponent - 1)//exponent)
    while hi-lo > 1:
        mid=(lo+hi)//2
        if mid**exponent <= n:
            lo = mid
        else:
            hi = mid
    return lo


def upper(x,n):
    D=10**15
    return F(root_floor(int(x*D**n),n)+1,D)


def term(d):
    """Upper bound in billionths for (16/(d/1000))**(18/5)."""
    return 1+root_floor(16000**18*10**45//d**18,5)


def lattice_sums():
    width=(92,61,98)
    sums=[0,0,0]
    for k in product(range(34), repeat=3):
        weight=2**sum(i>0 for i in k)
        p2=sum((d*i)**2 for d,i in zip(width,k))
        fourq2=sum((d*max(2*i-1,0))**2 for d,i in zip(width,k))
        if p2:
            sums[0]+=weight*term(isqrt(fourq2*250000))
            sums[2]+=weight*term(isqrt(p2*10**6)-16000)
        sums[1]+=weight*term(isqrt((fourq2+40000)*250000))
    assert all(n < cap for n,cap in zip(sums,[500000000,75000000,125000000]))
    print("Lattice upper bounds in billionths",sums)


def constants():
    k=F(".987")
    w=F("1.005")
    assert F("3.573e-7")**2 <= F("1.2768e-13")
    assert (F("3.573e-7")-F(".008")*F("8.4e-9"))**6 > F("1.265e-13")**3*w**5
    Z=5630000
    assert Z**2*F("1.265e-13")>4
    radius=2000
    h=F(".0111")
    assert F("7.34e-6")*2*radius/3+F("1.2e-7")*radius+F(".001") < h
    assert F("7.34e-6")+F("1.2e-7")+F("1e-5") < F("1.8e-5")
    c=F("6.5e-11")
    assert (1+F("4.6")/(16*c))**5 < (radius//16)**23
    assert sum(d*d for d in (92,61,98)) < (2*74)**2
    S=4*F("3.1416")*c*radius**3/(3*92*61*98)
    assert S*F("1.111") < F("4.404e-6")
    assert 3*F(".037")**2 + F(".037")**3 < F(".00416")
    assert S*F(".00416") < F("1.7e-8")
    assert F(".6")*F("1.2e-7")-F("1.7e-8") == F("5.5e-8")
    assert (F(".6")-F(".125")-16*F("1.8e-5"))/w > F(".47")
    rows=[
        ("1.52",F("6.055e-6"),"5.89e-6",".62","6.47"),
        (".09",F("5.5e-8"),"4.79e-8",".037",".383"),
        (".0111",-h/(1682000//4-radius),"-2.79e-8",".00453",".0473"),
    ]
    for y,flat,s,p,q in rows:
        y,s,p,q=map(F,(y,s,p,q))
        coef=F(".4")*y*upper(1/k**4,3)
        loss=coef*upper(1/k,2)*F("3.61e-7")/2
        lower=flat/upper(w**4,3) if flat>0 else flat*upper(1/k**4,3)
        assert lower-loss > s
        assert coef*upper(w,3) < p
        assert F("4.2")*y/k < q
        cost=(4*p**2+q**2/2)/(4*s) if s>0 else -s*Z**2+Z*(2*p+q/(2*F("1.4142")))
        assert cost<F(".47")*2200000
        print("Upper cost",float(cost))
    b=F("3.65e-7")
    assert b*b*F("4.5e20")/3==19983750
    assert b**4/9*F("1.01")*F("4.505e20")*Z**2 < 5343**2
    assert b**4*F("4.03e11")*2200000**3 < F("16.62")**4
    floor=19983750-5343**2/(4*F(".78"))-27*F("16.62")**4/(256*F(".22")**3)
    assert floor>10078000
    print("Lower bound",float(floor))


def relaxed_period():
    """Section 90. All norm comparisons and final costs use outward rounding."""
    lo, hi = F(".98"), F("1.02")
    c = F("1.037")
    v = F("1.073")
    assert lo**7 * F("1.074")**2 > 1 and hi**7 < v**2
    assert max(hi**4 / lo**3, hi / lo**6, hi**6 / lo) < c**4
    assert hi**3 * F("4.00e11") < F("4.3e11")
    v_lo, v_hi = F("4.5e20"), F("4.505e20")
    pi_lo = F("3.141592653589793238462643383279")
    ell = F("3.574e-7")
    assert 8 * (2*pi_lo)**3 / (U*V*FIBRE*Z_LENGTH) > ell
    assert c**2 * (3 * (X / (2*pi_lo))**2 + 100000) < 482000**2
    # Orthogonal variance parts use distinct components of the gradient.
    assert c**2 * max((Y / (2*pi_lo))**2, 100000) < 1370**2
    frac = F("3e-9")
    assert F("1.074")**2 / (1-frac) < F("1.16")
    tr = hi**3 / F(".00014")
    z = F("1.04") * F("1.28e-13")
    assert tr * z * F("1.16") * v_hi < F("6e11")
    assert tr * (z * 482000**2 + F(".53") * c**2) < 5000
    assert 4 * 1040 / X < F(".00248") < F(".0025") * (1-frac)
    a, d = F("5.862e6"), F("1.27e6")
    assert 2*c / (F(".99")*ell) < a
    assert 1370*900 / F(".99") + F(".05")*482000 < d
    coeff = F("6.52e6")
    assert (v / F(".9975"))**2 * (a*a + F(18, 13)*d*d) < coeff**2
    b = F("2e-7")
    A = F("1.6e7")
    trace = F("6e11") + F(90000, 13)*A
    assert (2*b)**2 * F("4.3e11") * trace < 225000**2
    assert trace / (2*b) < F(".004") * v_lo
    floor = F(".996")**2 * v_lo / coeff**2 - 225000
    assert floor > 10**7
    flux = 900**2 * ell**2 * v_lo / (4*c*c)
    grad = F(3, 2)*c*c*4*v_hi/(1024*X)
    assert flux > F("1.08e13") and grad < F("1.7e12")
    assert flux-grad > F("9e12")
    assert F("1e12") / v**2 > 10**7
    # Reference scalar upper bound in unwarped measure (K >= .987).
    # K^(-1/3), K^(-4/3) are both bounded above by K_min^(-2).
    assert (2 + F(7, 6)*F(".018"))*F("1.28e-13")*v_hi/F(".987")**2 < F("2e8")
    print("Relaxed exterior lower bounds", float(floor), float(flux-grad))



if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    fitted_exterior()
    constants()
    lattice_sums()
    relaxed_period()
