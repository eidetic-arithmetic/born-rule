"""Small exact tests of the equations in BFSS-Pair-Locality.md."""
import sympy as sp
from itertools import product


def injective():
    x, y, z = sp.symbols('x y z')
    ntests = 0
    # Work in rank three, already an irreducible quadratic over C.
    for degree, power in product(range(5), range(1, 4)):
        basis = [x**i*y**j*z**(degree-i-j)
                 for i in range(degree+1)
                 for j in range(degree-i+1) if degree-i-j < 2*power]
        quad = (x*x+y*y+z*z)**power
        for form in [x+sp.I*z, z, x+y+z]:
            cols = [sp.Poly(sp.rem(b*form**power, quad, z),
                            x, y, z).as_dict() for b in basis]
            targets = sorted(set().union(*(set(col) for col in cols)))
            m = sp.Matrix([[col.get(t, 0) for col in cols] for t in targets])
            assert m.rank() == len(basis)
            ntests += 1
    return ntests


def product_poles():
    # At two equal unit vectors: first and second mixed derivatives.
    x = sp.Matrix([1]+[0]*8)
    grad = -7*x
    hess = -7*sp.eye(9)+63*x*x.T
    assert hess.trace() == 0
    assert grad.dot(grad) == 49
    assert (hess*hess.T).trace() == 3528
    for order in range(1, 12):
        powers = [2*order-9-2*j for j in range(order)]
        radial = [p*(p+7) for p in powers]
        assert radial[-1] == 0 and all(radial[:-1])


if __name__ == "__main__":
    print("Injective mixed symbols", injective())
    product_poles()
    print("Radial and product-pole checks passed")
