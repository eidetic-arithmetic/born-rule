"""Orbit populations, proper marks, and the extra common regular orbit."""
from math import comb, prod
from check_split_bits import spaces


def cases(d):
    subs = [frozenset(h) for h in spaces(d)]
    full = frozenset(range(2**d))
    counts = [{}, {}]
    for h in subs:
        j = d-(len(h).bit_length()-1)
        counts[j % 2][h] = 2**(1+comb(j, 2)-j)
    b = prod(1+2**i for i in range(d))
    for c in counts:
        assert sum((len(full)//len(h))*v for h, v in c.items()) == b
    reg = frozenset([0])
    assert sum(reg in c for c in counts) == 1
    for c in counts:
        c[reg] = c.get(reg, 0)+1
    for h in subs:
        x, y = (sum((len(full)//len(k))*v for k, v in c.items() if h <= k)
                for c in counts)
        assert (x-y) == 2*int(h == full)
        if len(h)*4 <= len(full):
            assert all(any(k <= h for k in c) for c in counts)
    return b, b+len(full), len(subs)


def all_splits():
    for d in range(2, 31):
        b = prod(1+2**j for j in range(d))
        gaussian = [prod(2**d-2**i for i in range(j)) //
                    prod(2**j-2**i for i in range(j)) for j in range(d+1)]
        layers = [2**j*count for j, count in enumerate(gaussian)]
        assert sum(layers[1:])**4 <= 12**4*2**((d+1)**2)
        if d >= 8:
            assert 30*sum(layers[1:]) < b
        for side in (0, 1):
            counts = [2**(1+comb(j, 2)-j)*int(j % 2 == side) for j in range(d+1)]
            assert sum(a*x for a, x in zip(counts, layers)) == b
            assert all(a % 2 == 0 for a in counts[3:])
            assert sum((a+int(j > 0))*layers[j] for j, a in enumerate(counts)) == (
                b+sum(layers[1:]))
    # Nonnegativity tests for the four-point reflected root after squaring.
    for i in range(1, 33):
        for j in range(1, 33):
            if 2*i*i <= 32**2+j*j:
                for sign in (1, -1):
                    side = (32+sign*j)**2
                    assert 4*i*i*side <= 2*(32**2+j*j)*side


if __name__ == "__main__":
    all_splits()
    for d in range(2, 7):
        n, new, total = cases(d)
        print(f"{d-1} images: {n} -> {new}, {total} subgroup marks")
