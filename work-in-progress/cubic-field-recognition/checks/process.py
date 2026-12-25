"""Exact fixed-size checks for lossless extension and causal comparison.

Requires SymPy. The two rounds share a private register. All three
embeddings of K are evaluated. Nothing here proves a general dilation
theorem or an asymptotic frequency statement.
"""
from itertools import product
import sympy as s

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

theta = s.Symbol("theta", real=True)
omega = (-1+s.sqrt(-3))/2


def field(value):
    """Reduce an integral power polynomial over Q(sqrt(-3)) at theta."""
    terms = s.Poly(s.expand(value), theta, extension=s.sqrt(-3)).terms()
    return s.expand(sum(c*2**(n//3)*theta**(n % 3) for (n,), c in terms))


def same(a, b):
    assert a.shape == b.shape
    diff = (a-b).applyfunc(field)
    assert diff.is_zero_matrix, diff


def slots(a):
    return [(a.subs(theta, theta*w)).applyfunc(field)
            for w in (1, omega, s.conjugate(omega))]


def marked_gram(a):
    real, mark, other = slots(a)
    for e, f in ((real, mark), (mark, other), (real, other)):
        assert e.rows == f.rows
    return (other.T*mark).applyfunc(field)


def isometry(a):
    places = slots(a)
    for i, j in product(range(3), repeat=2):
        if i != j:
            same(places[i].T*places[j], s.eye(a.cols))


def two_rounds():
    u, v = 2+2*theta+theta**2, 3+2*theta+2*theta**2
    splitter = s.Matrix([u, v])
    isometry(splitter)
    planes = [s.Matrix([[s.expand(r).coeff(theta, j) for j in range(3)]
                        for r in entries]) for entries in
              ([1, u, v], [-2, 2+theta, 1+theta**2])]
    assert [p.det() for p in planes] == [2, -2]
    isometry(s.Matrix([-2, 2+theta, 1+theta**2])/3)

    # Target state u|00> + v|11>. The first output has already left.
    # A has one column per value of that output. X=A at round two.
    A = s.Matrix([[u*u, 0], [u*v, 0], [0, v]])
    Y = s.diag(u, v)
    same(marked_gram(A), marked_gram(Y))
    assert field(s.trace(marked_gram(A))-1) == 0
    gap = (Y.T*Y-A.T*A).applyfunc(field)
    kappa = u*u+v*v
    same(gap, s.diag(u*u*(1-kappa), 0))
    # Negative first entry at the real place since u,v > 1.
    # Refine only the final private register, keeping both outputs.
    refined = s.kronecker_product(Y, splitter)
    gap2 = (refined.T*refined-A.T*A).applyfunc(field)
    same(gap2, s.diag(0, v*v*(kappa-1)))
    R = s.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, u], [0, 0, v]])
    isometry(R)
    same(R*A, refined)
    # Unflatten the second output. Compare *all* history cross terms.
    actual = s.Matrix(2, 4, lambda m, p: refined[2*(p % 2)+m, p//2])
    intended = s.Matrix([[u, 0, 0, v]])
    C = marked_gram(actual)
    same(C, marked_gram(intended))
    prefix = s.Matrix(2, 2, lambda i, j: sum(C[2*i+b, 2*j+b]
                                             for b in range(2)))
    same(prefix, marked_gram(A))
    print("two rounds: negative extension gap, private refinement, "
          "singular extension and causal trace verified")


def transpose_test():
    # Use a finite tomography basis on each leg.
    swap = s.Matrix([[1, 0, 0, 0], [0, 0, 1, 0],
                     [0, 1, 0, 0], [0, 0, 0, 1]])
    neg = s.Matrix([0, 1, -1, 0])
    assert swap*neg == -neg
    assert s.Matrix(2, 2, lambda i, j: sum(swap[2*i+b, 2*j+b]
                                           for b in range(2))) == s.eye(2)
    probes = [s.Matrix(x) for x in ([1, 0], [0, 1], [1, 1],
                                     [1, theta*omega])]
    basis = s.Matrix.hstack(*[(x*x.H).reshape(4, 1) for x in probes])
    assert field(basis.det()) != 0
    for x, y in product(probes, repeat=2):
        z = s.kronecker_product(x, y)
        assert field((z.H*swap*z)[0]-(x.H*y)[0]*(y.H*x)[0]) == 0
    print("transpose: all 16 separate tests, causal trace and "
          "negative antisymmetric direction verified")


def bell():
    z = s.diag(1, -1)
    x = s.Matrix([[0, 1], [1, 0]])
    settings = (z, x, (3*z+4*x)/5, (3*z-4*x)/5)
    for a in settings:
        assert a*a == s.eye(2) and a.T == a
        p = (s.eye(2)+a)/2
        isometry(p.col_join(s.eye(2)-p))
    state = s.Matrix([1, 0, 0, 1])
    values = [(state.T*s.kronecker_product(a, b)*state)[0]/2
              for a, b in product(settings[:2], settings[2:])]
    assert values == [s.Rational(n, 5) for n in (3, 3, 4, -4)]
    assert sum(values[:3])-values[3] == s.Rational(14, 5)
    assert max(abs(a*(c+d)+b*(c-d)) for a,b,c,d in
               product((-1, 1), repeat=4)) == 2
    print("rational sharp circuits: CHSH 14/5, local deterministic bound 2")


if __name__ == "__main__":
    two_rounds()
    transpose_test()
    bell()
