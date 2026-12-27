"""Compare the square-root generating function with independent Poisson races."""
from fractions import Fraction as Q
from math import comb, factorial
from check_races import gamma_win


def series_product(a, b):
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(len(a))]


def exponential_kernel(length):
    # Series for D(z)=1/(1+sqrt(1-z))=(1-sqrt(1-z))/z.
    d = [Q(comb(2*j+2, j+1), (2*j+1)*4**(j+1)) for j in range(length)]
    a = [Q(1, 2)]*length
    for order in range(1, 13):
        a = series_product(a, d)
        for i, entry in enumerate(a):
            assert entry == gamma_win(i+1, order)


def signed_moments():
    # Probe laws from the even and odd parts of an lth difference.
    for l in range(1, 31):
        signed = [(-1)**j*comb(l, j) for j in range(l+1)]
        assert sum(max(0, a) for a in signed) == 2**(l-1)
        for k in range(l+1):
            m = sum(a*(j+1)**k for j, a in enumerate(signed))
            assert (m == 0) == (k < l)


def erlang_kernel(j, k):
    # exp(x) K_{j,k}(x), by integrating the Erlang(j) upper tail
    # at x plus an independent Erlang(j+k) wait.
    return [sum(Q(comb(j+k+t-1, t), factorial(i)*2**(j+k+t))
                for t in range(j-i)) for i in range(j)]


def degrees():
    seen = set()
    for i in range(2, 42, 2):
        a, b = erlang_kernel(i, 0), erlang_kernel(i, 1)
        assert a[0] == Q(1, 2) and b[0] == gamma_win(i, 1)
        diff = [y-x/2 for x, y in zip(a, b)]
        assert a[-1] > 0 and diff[-1] == 0
        assert diff[-2] == (i-1)*a[-1]/4
        assert not {i-2, i-1}.intersection(seen)
        seen.update([i-2, i-1])


def one_offset(length):
    # Rational signed point masses in the sine mixture check the formal
    # cancellation at z=1, not integrability of the continuous construction.
    points = [2, 3]
    weights = [2, -3]
    assert sum(Q(b, u) for b, u in zip(weights, points)) == 0
    total = Q()
    for j in range(length):
        total += sum(Q(b*u, (1+u*u)**(j+1)) for b, u in zip(weights, points))
        assert total == -sum(Q(b, u*(1+u*u)**(j+1)) for b, u in zip(weights, points))


if __name__ == "__main__":
    exponential_kernel(50)
    signed_moments()
    one_offset(50)
    degrees()
    print("600 series coefficients, 30 moment pairs, 50 cancellations and 40 kernel degrees passed")
