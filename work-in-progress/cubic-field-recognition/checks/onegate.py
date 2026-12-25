"""Fixed integer gate and two-input tomography. Run with SymPy.

All polynomial and rank checks are exact. The final decimal values just
report the two geometric rates in the completed construction.
"""
import sys
sys.dont_write_bytecode = True
import sympy as s
from process import field, isometry, marked_gram, omega, same, theta


def main():
    a = 1+theta+theta**2
    b = 30+24*theta+19*theta**2
    u = 13+10*theta+8*theta**2
    P = [a, b, u]
    D = s.Matrix([a, a, b, b, u, u, u])
    rows = [[d, sign*d] for d in P for sign in (1, -1)]
    R = s.Matrix(rows+[[u, 0], [0, u]])
    for d, value in zip(P, [theta-1, -12+2*theta+6*theta**2,
                            9-2*theta-4*theta**2]):
        same(marked_gram(s.Matrix([d])), s.Matrix([value]))
    isometry(R)
    isometry(D)
    assert R[:, 0] == D.col_join(s.zeros(1, 1))
    # Apply D independently to two signals. From those arms retain
    # two coordinates unchanged and apply R to (ax,ay) and (ax,by).
    # The first row of each of the latter two gives the cross readings.
    visible = s.Matrix([[u, 0], [0, u], [a*a, a*a], [a*a, a*b]])
    effects = [marked_gram(row).reshape(4, 1) for row in
               (visible[i, :] for i in range(4))]
    determinant = field(s.Matrix.hstack(*effects).det())
    assert determinant != 0
    # Nonzero exact determinant is a field statement after reduction.
    assert all(coefficient.is_algebraic for coefficient in
               s.Poly(determinant, theta, extension=s.sqrt(-3)).all_coeffs())
    overlap = field((D.T*D)[0].subs(theta, theta*omega))
    overlap_sq = field(overlap*s.conjugate(overlap))
    assert field(overlap_sq-1) != 0
    residual = field(marked_gram(s.Matrix([u]))[0])
    print("All six ordered pairs of embeddings pass for R and D.")
    print("Four simultaneously available effects have rank 4.")
    evaluate = lambda x: s.N(x.subs(theta, s.real_root(2, 3)), 12)
    print("retry probability", evaluate(residual))
    print("phase overlap", evaluate(s.sqrt(overlap_sq)))


if __name__ == "__main__":
    main()
