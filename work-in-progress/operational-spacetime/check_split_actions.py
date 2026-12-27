"""All subgroup inclusion decisions for small abelian and nonabelian actions."""
from itertools import permutations, product


class FiniteGroup:
    def __init__(self, elems, op):
        self.n = len(elems)
        self.g = range(self.n)
        lookup = {a: i for i, a in enumerate(elems)}
        self.mul = [[lookup[op(a, b)] for b in elems] for a in elems]
        self.inv = [row.index(0) for row in self.mul]
        assert self.mul[0] == list(self.g) and all(self.mul[i][0] == i for i in self.g)

    def subgroups(self):
        seen = {frozenset([0])}
        todo = list(seen)
        while todo:
            h = todo.pop()
            yield h
            missing = set(self.g)-h
            while missing:
                a = missing.pop()
                generators = h | {a}
                found = {0}
                frontier = [0]
                while frontier:
                    x = frontier.pop()
                    for y in generators:
                        z = self.mul[x][y]
                        if z not in found:
                            found.add(z)
                            frontier.append(z)
                found = frozenset(found)
                # The entire left coset generates the same subgroup with h.
                missing.difference_update(self.mul[a][i] for i in h)
                if found not in seen:
                    seen.add(found)
                    todo.append(found)

    def conjugates(self, h):
        return {frozenset(self.mul[self.mul[a][x]][self.inv[a]] for x in h)
                for a in self.g}

    def cosets(self, h):
        return {frozenset(self.mul[a][x] for x in h) for a in self.g}

    def convolve(self, p, q):
        out = [0]*self.n
        for i, j in product(self.g, repeat=2):
            out[self.mul[i][j]] += p[i]*q[j]
        return out

    def test(self):
        subs = list(self.subgroups())
        conj = {h: self.conjugates(h) for h in subs}
        cosets = {h: self.cosets(h) for h in subs}
        tested = 0
        for h in subs:
            n = self.n // len(h)
            if n <= 2 or (n == 3 and len(conj[h]) == 1):
                continue
            off = [c for c in cosets[h] if 0 not in c]
            f = max(off, key=lambda c: len(c.intersection(self.inv[x] for x in c)))
            reverse = {self.inv[x] for x in f}
            z = f | reverse
            e = (f & reverse) or z
            # Numerators of a single signed root, with common denominator sum(b).
            scale = 10**5 * self.n**5
            b = [scale*int(x not in z)-int(x in e) for x in self.g]
            b[0] += 16*self.n*scale+len(e)
            assert all(b[x] == b[self.inv[x]] for x in self.g)
            cube = self.convolve(self.convolve(b, b), b)
            assert min(cube) > 0 and sum(cube) == sum(b)**3 < 2*cube[0]
            negative = {l for l in subs if any(sum(b[x] for x in c) < 0 for c in cosets[l])}
            for l in subs:
                assert bool(negative & conj[l]) == any(k <= h for k in conj[l])
                tested += 1
        return len(subs), tested


def groups():
    for n in range(2, 13):
        yield FiniteGroup(range(n), lambda a, b: (a+b) % n)
    yield FiniteGroup(range(8), lambda a, b: a ^ b)
    for n in (3, 4):
        yield FiniteGroup(list(permutations(range(n))),
                          lambda a, b: tuple(a[i] for i in b))
    for n, units in [(4, [1, -1]), (7, [1, 2, 4])]:
        # Affine maps x -> a*x+b, including the nonabelian group of order 21.
        yield FiniteGroup(list(product(units, range(n))),
                          lambda a, b: (a[0]*b[0] % 7 if n == 7 else a[0]*b[0],
                                        (a[1]+a[0]*b[1]) % n))


if __name__ == "__main__":
    results = [group.test() for group in groups()]
    print(f"{len(results)} groups, {sum(s for s, _ in results)} subgroups, "
          f"{sum(k for _, k in results)} exact cube tests")
