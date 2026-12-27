"""Exact algebra for The Compact Charged State, §§585 and 589–595 and 601–605."""
from sympy import Rational, diff, exp, simplify, solve, symbols


def check_action_counting():
    s, t = symbols("s t")
    r, a, b, i, j = symbols("r a b i j", integer=True)
    h = a + b
    w = 2*r + a + 2*b
    # Volume, separated curvature pieces, form slots, and extra derivative slots.
    volume = exp(4*s + 7*t)
    action = volume * exp(-2*i*s - 2*(r-i)*t) * exp(-4*j*s - 4*(h-j)*t - b*t)
    origin = {s: 0, t: 0}
    energy = -diff(action, s).subs(origin)/4
    pressure = diff(action, t).subs(origin)
    assert energy == i/2 + j - 1
    assert simplify(pressure - (7-w-3*h+2*i+4*j)) == 0
    joint_force = diff(action.subs(s, t/4), t).subs(t, 0)
    assert simplify(joint_force - pressure + energy) == 0
    assert simplify(joint_force.subs(a, 8-2*r-2*b) -
                    (3*i/2-3*(h-j)).subs(a, 8-2*r-2*b)) == 0
    assert simplify(action.subs(s, t) - exp((11-w-3*h)*t)) == 0

    magnetic, electric = symbols("UB UE")
    maxwell = volume * (-magnetic*exp(-8*t) + electric*exp(-8*s))
    energy = -diff(maxwell, s).subs(origin)/4
    pressure = diff(maxwell, t).subs(origin)
    assert energy == magnetic + electric and pressure == magnetic + 7*electric
    assert -5*energy - pressure == -6*magnetic - 12*electric
    print("Metric action weights, joint cancellation, and Maxwell traces verified.")


def check_charge_response():
    t, z, z0 = symbols("t z z0")
    gravity, coefficient, charge = symbols("G C q")
    nt, ntt, nz, ntz, nzz = symbols("Nt Ntt Nz Ntz Nzz")
    v = symbols("v", positive=True)
    dz = z - z0
    interaction = nt*t + ntt*t**2/2 + nz*dz + ntz*t*dz + nzz*dz**2/2
    action = -gravity*v**3 + coefficient*v - v*z**2 + charge*z + interaction
    # dv/dt = 3v. Solve both stationarity equations before eliminating z.
    def dt(function):
        return diff(function, t) + 3*v*diff(function, v)

    origin = {t: 0, v: 1, z: z0}
    stationary = solve([dt(action).subs(origin), diff(action, z).subs(origin)],
                       [coefficient, charge])
    action = action.subs(stationary)
    electric_branch = solve(diff(action, z), z)[0]
    reduced = action.subs(z, electric_branch)
    curvature = dt(dt(reduced)).subs(origin)
    expected = -54*gravity + ntt - 3*nt + (ntz-6*z0)**2/(2-nzz)
    assert simplify(curvature - expected) == 0
    slope = symbols("electric_branch_slope")
    electric_equation = diff(action, z).subs(z, z0 + slope*t)
    degenerate = dt(electric_equation).subs(origin).subs(nzz, 2)
    assert simplify(degenerate) == ntz - 6*z0

    no_interaction = dict.fromkeys((nt, ntt, nz, ntz, nzz), 0)
    baseline = simplify(reduced.subs(no_interaction))
    difference = baseline - baseline.subs(v, 1)
    assert simplify(difference + (v-1)**2*((v+2)*gravity - z0**2/v)) == 0
    assert simplify(curvature.subs(no_interaction)) == -54*gravity + 18*z0**2
    print("Fixed-displacement Hessian, degenerate compatibility, and finite difference verified.")


def check_normalizations():
    j, magnetic, electric, slack, eta = symbols("J UB UE slack eta", nonnegative=True)
    trace_bill = 9*j + 6*magnetic + 12*electric
    extra_energy = (trace_bill + slack)/2
    total_energy = extra_energy + magnetic + electric
    internal_action = 2*(j-total_energy)
    gravity = (4*j-internal_action)/2
    assert simplify(gravity - 7*electric) == 11*j/2 + 4*magnetic + slack/2
    remainder_bound = (6-eta)*extra_energy + trace_bill
    assert simplify(remainder_bound - (4-eta/2)*trace_bill) == slack*(6-eta)/2

    # Required negative signed count, divided by the original sphere
    # volume in gravitational units, from the fixed-charge curvature.
    anomaly_slope = symbols("anomaly_slope")
    cost = solve(-54*gravity + 18*electric - 3*anomaly_slope,
                 anomaly_slope)[0]
    assert simplify(-cost) == 99*j + 72*magnetic + 120*electric + 9*slack
    k, v2 = symbols("k V2", positive=True)
    assert simplify(Rational(8, 3)/k**2 * (3*k*v2) - 8*v2/k) == 0

    t, z, warp = symbols("t z A")
    volume_scale = exp(7*t)
    warp_shift = -Rational(7, 2)*t
    assert exp(2*warp_shift)*volume_scale == 1
    assert exp(2*warp_shift + 9*t) == exp(2*t)
    # W times the squared frame amplitude of the fixed coordinate form, per c².
    weighted_phi_squared = exp(4*warp)*exp(-8*warp)
    assert weighted_phi_squared == exp(-4*warp)
    inverse_warp_integral = symbols("integral_exp_minus_4A", positive=True)
    amplitude_squared = solve(z*inverse_warp_integral/4 - 1, z)[0]
    assert amplitude_squared*inverse_warp_integral == 4

    for flux_factors in (0, 1):
        local = exp((11-8-3*flux_factors)*t)*(1+z)**flux_factors
        assert diff(local, t, 2) - 3*diff(local, t) == 0
        assert diff(local, t, z) == diff(local, z, 2) == 0
    print("Trace and electric bounds, volume and charge normalization, and signed mode count verified.")


def check_page_response():
    # A general magnetic tangent, with its own representative and Page slope.
    v, r, y = symbols("v r y")
    s, z, db = symbols("s z db")
    grav, u, m, w = symbols("G UB magnetic_pair tangent_norm")
    theta, shift, twist = symbols("theta shift twist")
    coef, charge, beta, gap = symbols("C0 Q beta D")
    weighted_norm = u + 2*m*r + w*r*r
    page = theta + shift*r + twist*r*r/2
    alpha = -gap-z*beta
    response = alpha/v - (2*m+z*shift)*r/v + beta*y/v
    action = -grav*v**3 + v*(coef+weighted_norm-y**2) + (charge+page)*y + response
    point = {v: 1, r: 0, y: z}
    first = [diff(action, var).subs(point) for var in (v, r, y)]
    assert simplify(first[1]) == 0
    stationary = solve(first, [charge, coef])
    assert simplify(stationary[charge]) == 2*z-theta-beta
    assert simplify(stationary[coef]+u) == 3*grav+z**2-gap
    # Eliminate y exactly in the supporting functional, then take its Hessian.
    supporting = action.subs(stationary)
    red = supporting.subs(y, solve(diff(supporting, y), y)[0])
    t = symbols("t")
    actual = diff(red.subs({v: 1+s*t, r: db*t}), t, 2).subs(t, 0)
    expected = (2*((z+beta/2)**2-3*grav-gap)*s**2
                + (8*m-beta*shift)*db*s
                + (2*w+z*twist+shift**2/2)*db**2)
    assert simplify(actual-expected) == 0
    # Vary the primitive P itself by v^(-1/2), so the Page term scales by v^(-1).
    aligned = actual.subs({s: 1, db: -Rational(1, 2), m: u, w: u,
                           shift: 2*theta, twist: 2*theta})
    conditions = {beta: 2*z-charge-theta, gap: 2*u+3*z*theta-2*z*z+z*charge}
    test = charge**2-7*z*charge+14*z**2-12*grav-5*u-5*gap
    assert simplify((2*aligned-test).subs(conditions)) == 0
    print("Full magnetic Hessian and unshifted Page coefficient verified.")


if __name__ == "__main__":
    check_action_counting()
    check_charge_response()
    check_normalizations()
    check_page_response()
