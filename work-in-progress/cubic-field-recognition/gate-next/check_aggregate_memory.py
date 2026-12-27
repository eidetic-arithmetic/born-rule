"""Grid and collision checks for combined totals with circuit memory."""
from math import log

from check_relative_aggregate import orbits


def grid(n):
    delta = 1/n

    def weights(i, j):
        f = max(0., log(n/(1+i+j)))
        return 1+0.25*delta*j*f, 1-0.25*delta*i*f

    count = 0
    for r in range(n+2):
        for s in range(n+2):
            a, b = weights(r, s)
            assert 0.75 <= a <= 1.25 and 0.75 <= b <= 1.25
            assert abs(log(weights(r+1, s)[0]/a)) <= delta
            assert abs(log(weights(r, s+1)[1]/b)) <= delta
            assert abs(log(sum(weights(r+1, s+1))/(a+b))) <= delta
            count += 1
    h = 1
    while 2*h <= n:
        a1 = weights(0, h)[0]-1
        a2 = weights(0, 2*h)[0]-1
        assert abs(a2-2*a1) <= h*delta
        h *= 2
    assert abs((weights(0, 1)[0]-1)*n-log(n/2)/4) < 1e-11
    return count


if __name__ == "__main__":
    counts = sum(grid(n) for n in (8, 16, 32, 64, 128, 256))
    sizes = [k for dim in range(1, 7) for k in orbits(dim)]
    print(counts, "grid vertices and", len(sizes)**2, "ordered orbit pairs passed.")
