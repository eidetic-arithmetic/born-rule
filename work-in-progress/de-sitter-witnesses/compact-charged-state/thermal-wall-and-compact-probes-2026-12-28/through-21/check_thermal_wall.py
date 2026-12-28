"""Exact algebra checks for Thermal-Wall-Reconstruction.tex, sections 8-21.

Run python3 -B check_thermal_wall.py with SymPy. No PDE existence proof
or numerical evolution is asserted by this script.
"""
from itertools import combinations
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

def geometry_checks():
    # Null velocity weights of Theorem 13.1, using a^2+b^2=2.
    a, b = symbols("a b", positive=True)
    f = a/(a+b)
    zero(f*a**2+(1-f)*b**2 - (a**2+b**2-a*b))
    zero((1-f)**2*a**2/f+f**2*b**2/(1-f)-a*b)
    zero(f*b**2+(1-f)*a**2-a*b)
    # All pairs among nine electric and 36 magnetic weights.
    one = Matrix.ones(9,1)
    e = [eye(9).col(i) for i in range(9)]
    electric = [one/9-x for x in e]
    magnetic = {(i,j):e[i]+e[j]-2*one/9 for i,j in combinations(range(9),2)}
    def norm(x):
        return x.dot(x)
    def avg(xs):
        return sum(xs, Matrix.zeros(9,1))/len(xs)
    def cost(K, d):
        return norm(K)/8 + 2*norm(d)-2 - d.dot(K)
    letters = [((i,),d) for i,d in enumerate(electric)] + list(magnetic.items())
    for (I,x),(J,y) in combinations(letters,2):
        conflict = (len(I)==1 and len(J)==2 and I[0] in J) or (
            len(I)==len(J)==2 and not set(I).intersection(J))
        zero(norm(x-y)-(4 if conflict else 2))
    # Adapted supports, up to permutation: electric, star plus electric,
    # and three-space plus electric. Check every possible block dimension.
    groups = [electric[:r] for r in range(1,10)]
    for k in range(1,9):
        star = [magnetic[0,j] for j in range(1,k+1)]
        G = avg(star)
        zero(norm(G)-R(5,9)-R(1,k))
        margin = R(32,9)*norm(G) - R(14,9)**2
        assert (margin>0 if k<8 else margin==0)
        for r in range(9-k):
            groups.append(star+electric[k+1:k+1+r])
    triangle = [magnetic[i,j] for i,j in combinations(range(3),2)]
    groups.extend(triangle+electric[3:3+r] for r in range(7))
    for S in groups:
        H = avg(S)
        for d in S:
            zero(cost(4*H,d)+R(2,len(S)))
    zero(R(10,9)*(1-R(10,19))-R(10,19))
    zero(R(10,19)-R(4,9)-R(14,171))
    # Equal electric second moments in a magnetic plane.
    B = magnetic[0,1]
    K = 4*B/7
    zero(norm(K-4*(R(3,7)*B+R(4,7)*avg(electric[:2]))))
    for d in [B]+electric[:2]:
        zero(cost(K,d)-R(2,7))
    zero(norm(K)/8+R(2,7)-R(4,9)+R(2,21))
    print(f"Affine weights, 990 letter pairs, {len(groups)} block patterns, "
          "magnetic threshold and opposite width powers passed")

if __name__ == "__main__":
    bulk_checks()
    wall_checks()
    geometry_checks()
