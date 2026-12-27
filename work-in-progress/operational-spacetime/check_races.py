"""Winner energies with ties and exact moment identities for serial races."""
from fractions import Fraction as Q
from itertools import product
from math import comb


def singleton(f, g):
    # Singleton is drawn from f. Entrants from g are independent.
    p = 0
    for x, y, z in product(range(len(f)), repeat=3):
        if x <= min(y, z):
            p += f[x]*g[y]*g[z]/(1+(x == y)+(x == z))
    return p


def verify(f, g):
    prob = (singleton(f, g)+singleton(g, f))/2
    energy = gap = a = 0
    for x, y in zip(f, g):
        b = a+(x-y)/2
        energy += (x+y)*(a*a+a*b+b*b)/3
        gap = max(gap, 2*abs(b))
        a = b
    assert a == 0 and prob == Q(1, 3)+energy
    assert gap**3/6 <= energy <= gap**2/2-gap**3/3
    assert (energy == 0) == (f == g)


def gamma_win(j, k):
    # Times to j+k and j events for two unit-rate Poisson clocks.
    n = 2*j+k-1
    return Q(sum(comb(n, i) for i in range(j+k, n+1)), 2**n)


def moment(j, k):
    # Im(phi^k)/Im(phi) at r=|phi|^2=Re(phi). Chebyshev recurrence.
    prev, curr = {}, {0: 1}
    for _ in range(1, k):
        new = {i+1: 2*curr.get(i, 0)-prev.get(i, 0) for i in prev.keys() | curr.keys()}
        prev, curr = curr, new
    return sum(c*Q(comb(2*(j+i), j+i), 4**(j+i)) for i, c in curr.items())


def batch():
    # Generate 1-sqrt(1-z) by the finite Galton-Watson tree recursion.
    p = [Q(0), Q(1, 2)]
    for n in range(2, 36):
        p.append(sum(p[k]*p[n-k] for k in range(1, n))/2)
        assert p[n] == Q(comb(2*n, n), (2*n-1)*4**n)


if __name__ == "__main__":
    laws = [tuple(Q(x, 4) for x in p) for p in product(range(5), repeat=3) if sum(p) == 4]
    for f, g in product(laws, repeat=2):
        verify(f, g)
    for j, k in product(range(1, 33), range(1, 10)):
        assert 1-2*gamma_win(j, k) == moment(j, k)
        assert 2*(gamma_win(j+1, k)-gamma_win(j, k)) == moment(j, k)-moment(j+1, k)
    batch()
    print("225 tied triple laws, 288 serial moment tests and 35 batch coefficients passed")
