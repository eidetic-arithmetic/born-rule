"""Independent checks for A Separated Pulse for the Absolute Pressure.

Run python3 -B check_separated_pressure.py with SymPy.
All equalities use exact arithmetic. None checks causal evolution numerically.
"""

from sympy import Matrix, Rational as Q, eye, zeros, diag, symbols, diff, trace
from sympy import cancel, expand, integrate, prod


def rotations():
    # Mixed tensors in eleven-dimensional Lorentz coordinates.
    eta = diag(-1, *([1]*10))
    omega = zeros(11)
    for a in range(5):
        omega[a, 5+a] = 1
        omega[5+a, a] = -eta[a, a]
    assert omega.T*eta == -eta*omega
    # Normal not aligned with a coordinate axis, with a time component.
    n = Matrix([Q(3, 4), 1, 0, 0, Q(3, 4)])
    proj = eye(5)-n*n.T*eta[:5, :5]
    assert proj*proj == proj and trace(proj) == 4
    for i in range(11):
        for j in range(i+1):
            source = zeros(11)
            source[i, j] = source[j, i] = 1
            s = eta*source
            a = -trace(proj*s[:5, :5])/4
            nblock = s[5:10, 5:10]+2*a*eye(5)
            algebraic = s*omega-omega*s
            assert trace(proj*algebraic[:5, 5:10]) == 4*a-trace(proj*nblock)

    # A rational Lorentz transform (Cayley map) and all 66 tensor entries.
    lmap = (eye(11)-omega/7).inv()*(eye(11)+omega/7)
    assert lmap.T*eta*lmap == eta
    inv = lmap.inv()
    b, d = lmap[:4, 4:], lmap[4:, 4:]
    e, f = inv[:4, :4], inv[:4, 4:]
    r = b.T*(b*b.T).inv()
    z = r*e.inv()
    assert b*r == eye(4) and f*d == -e*b
    data = symbols("s:66")
    src = zeros(11)
    for k, (i, j) in enumerate((i, j) for i in range(11) for j in range(i+1)):
        src[i, j] = src[j, i] = data[k]
    s = eta*src
    a = -trace(s[:4, :4])/4
    nblock = s[4:, 4:]+2*a*eye(7)
    retained = e*s[:4, 4:]*d+f*s[4:, :4]*b+f*nblock*d
    assert expand(trace(z*((inv*s*lmap)[:4, 4:]-retained))-4*a) == 0


def first_force(core):
    """Compute the metric Lie derivative directly on a collar or in the core."""
    t, x, y, z = symbols("t x y z")
    coords = [t, x, y, z]
    w = 2+y+z
    # Choose nu_0 = 1/w, hence p_0 = 1. V = (z,-y).
    eps, delta = Q(1, 5), Q(-1, 6)
    sigma = eps*y*(1+z)
    lam = z*(1+z)-y**2
    cutoff = 1 if core else t*x + x**2
    pulse = (1+t)*(1+x) if core else 0
    clock = t+sigma*cutoff
    m = 1+delta*lam*pulse
    scale = 1+clock+clock**2
    # V + W1 in the core. The other five internal components vanish.
    field = Matrix([-eps*lam*cutoff/diff(clock, t), 0, z/m, -y/m])
    # Keep the 2 x 2 external timing block and both other spatial diagonals.
    ext = diag(0, 1, 1, 1)
    dc = Matrix([diff(clock, t), diff(clock, x), 0, 0])
    ext = w*scale*(ext-dc*dc.T)
    vals = {t: Q(1, 3), x: Q(1, 5), y: Q(-2, 7), z: Q(5, 8)}

    def at(f):
        return f.subs(vals, simultaneous=False)

    grad = zeros(4)
    for a, c in enumerate(coords[:2]):
        grad[0, a] = at(diff(field[0], c))
    # Field is ordered (t,x,y,z), but metric here is the 4 x 4 EXTERNAL block.
    # g_{mu i}=0, so derivatives of the two vertical slots contribute only
    # via directional differentiation of the external metric entries.
    lie = grad.T*at(ext)+at(ext)*grad
    for k, c in enumerate(coords):
        lie += at(field[k])*at(ext.diff(c))
    endo = at(ext).inv()*lie
    chi = trace(endo)/4
    assert endo == chi*eye(4)
    # Internal trace/2 from the determinant derivative, independently of W1.
    nu = m/w
    half = sum(at(field[k])*at(diff(nu, c))/at(nu)
               for k, c in enumerate(coords)) + at(diff(field[2], y)+diff(field[3], z))
    actual = (chi+half)*at(w*scale*nu)
    expected = -eps*delta*at(lam**2*diff(scale*pulse, t))
    assert cancel(actual-expected) == 0
    return actual


def reference():
    """A polynomial profile on [0,1]. Independently integrate both signs."""
    t, y, eps = symbols("t y eps")
    # L(t)=1+t+t^2, sigma=eps*y, integral of lambda^2 absorbed into dy.
    L = 1+t+t**2
    q = integrate(L.subs(t, t+eps*y), (y, -1, 1))
    pulse = t**4*(1-t)**4
    raw = integrate(-L*diff(pulse*q, t), (t, 0, 1))
    transferred = integrate(diff(L, t)*pulse*q, (t, 0, 1))
    assert expand(raw-transferred) == 0
    assert raw.subs(eps, 0) > 0 and raw.coeff(eps, 2) > 0
    return raw


def page():
    # Time density and the whole spatial inverse metric raised on dt ^ vol3.
    w, a, nu = symbols("w a nu", positive=True)
    density = w**2*a**3*nu
    volume_legs = prod(1/(w*a**2) for _ in range(3))
    assert density*volume_legs/w == nu/(a**3*w**2)
    assert density*volume_legs == nu/(a**3*w)


if __name__ == "__main__":
    rotations()
    page()
    assert first_force(False) == 0
    assert first_force(True) != 0
    print("Reference integral:", reference())
    print("Exact rotation, finite boost, Page density and clock-strain checks passed.")
