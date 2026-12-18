"""Finite numerical checks of the star image and line classification, standard library."""
from itertools import combinations, product
from math import atanh, cosh, exp, fsum, log, sinh, sqrt, tanh

spins = list(product((-1, 1), repeat=4))
pairs = list(combinations(range(4), 2))
opposites = [((0, 1), (2, 3)), ((0, 3), (1, 2)), ((0, 2), (1, 3))]


def coefficients(bonds):
    w = [log(cosh(sum(s * j for s, j in zip(row, bonds)))) for row in spins]
    pair = {(a, b): fsum(t[a] * t[b] * v for t, v in zip(spins, w)) / 16
            for a, b in pairs}
    four = fsum(a*b*c*d*v for (a,b,c,d), v in zip(spins, w)) / 16
    return pair, four


def reconstruct(pair, four):
    w = [exp(fsum(row[i]*row[j]*pair[i, j] for i, j in pairs)
             + four*row[0]*row[1]*row[2]*row[3]) for row in spins]
    mean = {(i, j): fsum(v*s[i]*s[j] for v, s in zip(w, spins))/fsum(w)
            for i, j in pairs}
    first = sqrt(mean[0, 1]*mean[0, 2]/mean[1, 2])
    return [atanh(first)] + [atanh(mean[0, i]/first) for i in range(1, 4)]


def check_star():
    for bonds in product((-.71, -.18, .24, .49, .81), repeat=4):
        pair, four = coefficients(bonds)
        for ij, kl in opposites:
            assert abs(tanh(2*pair[ij])*tanh(2*pair[kl])+tanh(2*four)) < 1e-13
            lhs = sinh(4*pair[kl])/sinh(4*pair[ij])
            rhs = (sinh(2*bonds[kl[0]])*sinh(2*bonds[kl[1]]) /
                   (sinh(2*bonds[ij[0]])*sinh(2*bonds[ij[1]])))
            assert abs(lhs-rhs) < 1e-10
        for j, k in zip(bonds, reconstruct(pair, four)):
            assert abs(j - (k if bonds[0] > 0 else -k)) < 1e-12


def check_lines(n, signed):
    c = .09
    sequences = []
    for start in ((.2, .45) if not signed else (.21, .35, .76)):
        line = []
        for _ in range(n):
            line.append((atanh(start)/2, atanh(c/start)/2))
            start = -c/start if signed else start
        sequences.append(line)
    seen = set()
    for choices in product(range(len(sequences)), repeat=2*n):
        faces = {}
        for i, j in product(range(n), repeat=2):
            pair = {}
            pair[0, 2] = pair[1, 3] = atanh(sqrt(c))/2
            for k, l, axes in [(i, j, opposites[0]), (j, i, opposites[1])]:
                sign = (-1)**k if signed else 1
                offset = n if axes == opposites[1] else 0
                for key, val in zip(axes, sequences[choices[k+offset]][l]):
                    pair[key] = sign*val
            four = -atanh(c)/2
            recovered, term = coefficients(reconstruct(pair, four))
            assert abs(term-four) < 1e-12
            assert max(abs(recovered[key]-pair[key]) for key in pairs) < 1e-12
            faces[i, j] = recovered
        total = 0 if signed else (atanh(.2)+atanh(.45))/2
        for (i, j), f in faces.items():
            assert abs(f[0, 1]+faces[i, (j-1)%n][2, 3]-total) < 1e-12
            assert abs(f[0, 3]+faces[(i-1)%n, j][1, 2]-total) < 1e-12
        seen.add(tuple(round(f[key], 8) for f in faces.values() for key in pairs))
    assert len(seen) == len(sequences)**(2*n)
    return len(seen)


if __name__ == "__main__":
    check_star()
    print("625 stars checked, positive 3x3 alternatives:", check_lines(3, False))
    print("Sampled signed 4x4 alternatives:", check_lines(4, True))
