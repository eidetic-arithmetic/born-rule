"""Exact finite witnesses for Section 45. Run with Python 3 and SymPy.

Use independent formal conjugates b and amplitudes z. Supply a real
Hermitian polynomial loss homogeneous of bidegree (d,d). Constants in
one-copy residuals must be multiplied by sum(b_i*z_i) before squaring.
The output is a congruence, not a similarity, of the symmetric compression.
"""
import sympy as sp


def compression(loss, b, z, copies, margin=0):
    """Gram matrix for (loss - margin) on unit vectors at level copies."""
    if not b or len(b) != len(z) or len(set(b + z)) != 2 * len(b):
        raise ValueError("Use two disjoint lists of independent variables")
    dim = len(z)
    norm = sum(x*y for x, y in zip(b, z))
    terms = sp.Poly(loss, *b, *z).terms()
    degree = sum(terms[0][0][:dim])
    if copies < degree or any(sum(a[:dim]) != degree or sum(a[dim:]) != degree
                              for a, _ in terms):
        raise ValueError("Check bidegree or increase the copy count")
    poly = sp.Poly((loss-margin*norm**degree)*norm**(copies-degree), *b, *z)

    def powers(n, k):
        if k == 1:
            yield (n,)
        else:
            for i in range(n+1):
                for tail in powers(n-i, k-1):
                    yield (i,) + tail

    index = {p: i for i, p in enumerate(powers(copies, dim))}
    matrix = sp.zeros(len(index))
    for a, value in poly.terms():
        matrix[index[a[:dim]], index[a[dim:]]] = value
    if matrix != matrix.H:
        raise ValueError("Loss must be Hermitian")
    return matrix


def certify(matrix):
    """Exact Sylvester criterion. Undecidable symbolic signs fail closed."""
    if matrix != matrix.H or matrix.has(sp.Float):
        raise ValueError("Use exact Hermitian input")
    return all(matrix[:j, :j].det().is_positive is True
               for j in range(1, matrix.rows+1))


if __name__ == "__main__":
    b = sp.symbols("b:2")
    z = sp.symbols("z:2")
    norm = b[0]*z[0]+b[1]*z[1]
    x = b[0]*z[1]+b[1]*z[0]
    y = sp.I*(b[1]*z[0]-b[0]*z[1])
    axis = b[0]*z[0]-b[1]*z[1]
    pure = x**2+y**2+axis**2
    assert compression(pure, b, z, 2) == sp.diag(1, 2, 1)
    incompatible = (x-norm)**2+(axis-norm)**2
    feasible = x**2+(axis-norm)**2
    for n in range(2, 9):
        assert not certify(compression(feasible, b, z, n))
        mat = compression(incompatible, b, z, n)
        assert certify(mat) == (n >= 3)
        if n == 3:
            assert [mat[:i,:i].det() for i in range(1,5)] == [5, 41, 132, 16]
        print(n, certify(mat), mat.det())
    # A purification with maximally mixed marginal passes all Pauli tests.
    u, v = sp.symbols("u:4"), sp.symbols("v:4")
    I = sp.eye(2)
    mixed = sum((sp.Matrix(u).T*sp.kronecker_product(p, I)*sp.Matrix(v))[0]**2
                for p in (sp.Matrix([[0,1],[1,0]]), sp.Matrix([[0,-sp.I],[sp.I,0]]),
                          sp.diag(1,-1)))
    assert not certify(compression(mixed, u, v, 2))
