"""Exact algebra checks for Thermal-Wall-Reconstruction.tex, sections 8-11.

Run python3 -B check_thermal_wall.py with SymPy. No PDE existence proof
or numerical evolution is asserted by this script.
"""
from sympy import Matrix, Rational as R, diag, eye, simplify, symbols, trace

def zero(expr):
    assert simplify(expr) == 0, expr

def square(A):
    return trace(A*A)

def wall_checks():
    t, v, s, f = symbols("t v s f", positive=True)
    # Charge planes need not commute, and the marked basis need not be orthogonal.
    a = Matrix([1, 2, 3, 0, 1, 0, 0, 0, 0])
    b = Matrix([0, 1, 2, 1, 0, 0, 0, 1, 0])
    c = Matrix([1, 0, 0, 0, 1, 0, 1, 0, 0])
    E = a*a.T/a.dot(a)
    B = b*b.T/b.dot(b) + c*c.T/c.dot(c)
    assert E*B != B*E
    S = eye(9)
    S[0, 1], S[3, 4] = 2, -1
    def change(K):
        return S.inv()*K*S
    d = change(eye(9)/9 - E)
    m = change(B - 2*eye(9)/9)
    D = f*d + (1-f)*m
    zero(trace(D))
    zero(square(d)-R(8,9))
    zero(square(m)-R(14,9))
    var = f*square(d-D) + (1-f)*square(m-D)
    pressure = (7*f-5*(1-f))/9
    zero(R(4,9) + pressure + 2*square(D) + 2*var - 3)
    X = change(diag(2,-1,-2,0,1,0,0,0,0) + a*b.T+b*a.T - 2*a.dot(b)*eye(9)/9)
    # The sign of the chosen wall cancels from the squared identities.
    P = 4*D/t
    Z = v*(P-X)
    incoming, outgoing = X-Z, X+Z
    ratio = (1-v)/(1+v)
    assert ((outgoing-P)-ratio*(incoming-P)).applyfunc(simplify).is_zero_matrix
    ctime = t*(square(X)+square(Z)+2*v*trace(X*Z))/8
    clock = ctime - trace(D*(X+v*Z)) + (3-R(4,9)-pressure)/t
    zero(clock - t*ratio*square(incoming-P)/8 - 2*var/t)
    # Independent check of the jump via all nine directional pressures.
    p = change(f*(eye(9)-2*E)+(1-f)*(2*B-eye(9)))
    orbit = eye(9)/9 + 2*D
    Ktrace = (1-trace(p))/9
    assert (orbit - Ktrace*eye(9) - p).applyfunc(simplify).is_zero_matrix
    zero(-(Ktrace-trace(orbit)) + Ktrace - 1)
    # Unit incoming excess. Check zero rest flux and acceleration cancellation.
    zero((1+v)**2 * ratio**2 - (1-v)**2)
    zero((v*(ratio**2+1)+ratio**2-1)/16 + v*ratio/8)
    print("Mixed electric/magnetic junction, clock, reflection and defect checks passed")

def bulk_checks():
    t, z = symbols("t z", positive=True)
    # Arbitrary jets, including the commutator in the Maurer-Cartan identity.
    U = Matrix([[1,2],[2,-1]])
    V = Matrix([[0,3],[3,0]])
    Uz = Matrix([[4,1],[5,-4]])
    Vz = Matrix([[3,2],[2,-3]])
    Ut, Vt = Vz-U/t, Uz-(U*V-V*U)
    zero(t*trace(U*Uz+V*Vz)/4 - trace(U*V)/4 - t*trace(Ut*V+U*Vt)/4)
    for sign in [-1,1]:
        P = U + sign*V
        L = Ut + sign*Vt - sign*(Uz + sign*Vz)
        zero(square(P) + 2*t*trace(P*L) + trace((U+V)*(U-V)))
    exps = [R(-5,7)] + [R(1,7)]*8 + [R(4,7)]
    zero(sum(exps)-1)
    zero(sum(e*e for e in exps)-1)
    zero(-R(4,9)+2*R(8,9)-R(4,3))
    zero(1+R(4,3)-R(16,3)+3)
    zero(8*77-28*20+35*2-126)
    zero(8*R(-49,2)-28*2+252)
    print("Constraint integrability, characteristic energies, Kasner and split checks passed")

if __name__ == "__main__":
    bulk_checks()
    wall_checks()
