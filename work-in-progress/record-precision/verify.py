"""Two triangles. By default check triangles.csv, use --write to regenerate.

For a custom law use --rates atoms.csv --out table.csv. Input columns
w0,w1,u0,u1,mass with one row per positive atom including all partners.
"""
import argparse
import csv
import io
from itertools import product
from math import cos, exp, pi, tanh
from pathlib import Path

import numpy as np

ARCHIVE = Path(__file__).with_name("triangles.csv")
Q = list(product(range(5), repeat=2))
WORDS = list(product(range(5), repeat=4))
INDEX = {v: i for i, v in enumerate(WORDS)}
EDGES = [(0, 1), (1, 2), (2, 3), (2, 0), (3, 1)]
CYCLES = np.array([[1, 1, 0, 1, 0], [0, 1, 1, 0, 1]])
ZERO = (0, 0)
BASIS = [INDEX[(0, 0, 1, 0)], INDEX[(0, 0, 0, 1)]]
LIFT_COSTS = [[0, 12, 3, 3, 12], [12, 27, 11, 19, 16], [3, 11, 8, 4, 19],
              [3, 19, 4, 8, 11], [12, 16, 19, 11, 27]]
A1, A2 = [1 - cos(2*pi*i/5) for i in (1, 2)]
FLOOR = .01
ETA = .00006
TARGET = .004


def neg(v):
    return tuple(-a % 5 for a in v)


def orbit(v, dual=False):
    a, b = v[:2], v[2:]
    if dual:
        a, b = b, a
    for j in range(5):
        c = tuple((x+j*y) % 5 for x, y in zip(a, b))
        w = b+c if dual else c+b
        yield w
        yield neg(w)


def lift(k):
    if neg(k) < k:
        return -lift(neg(k))

    def feasible():
        for r, s in product(range(-4, 5), repeat=2):
            if (3*r % 5, 3*s % 5) == k:
                yield np.array([r, s]) @ CYCLES
    return min(feasible(), key=lambda m: m@m)


def validate(mu):
    if mu[0] != 0 or not np.all(np.isfinite(mu)) or (mu < 0).any():
        raise ValueError("invalid law or origin")
    if mu.sum() > 1+1e-13 or np.any((mu > 0) & (mu < FLOOR)):
        raise ValueError("law violates size or floor promise")
    for i in np.flatnonzero(mu):
        if any(mu[INDEX[u]] != mu[i] for u in orbit(WORDS[i])):
            raise ValueError("missing partner or unequal orbit rates")
    return mu


def law(orbits):
    mu = np.zeros(len(WORDS))
    for v, mass in orbits:
        for u in set(orbit(v)):
            mu[INDEX[u]] += mass
    return validate(mu)


def parse(path):
    mu = np.zeros(len(WORDS))
    with path.open(newline="") as src:
        for row in csv.DictReader(src):
            v = tuple(int(row[x]) for x in ("w0", "w1", "u0", "u1"))
            if mu[INDEX[v]] or not float(row["mass"]) > 0:
                raise ValueError("duplicate or nonpositive atom")
            mu[INDEX[v]] = float(row["mass"])
    return validate(mu)


def exact_rank(dots, reps):
    # Reduce twice (1 - cos) at a primitive fifth root modulo 11.
    # Full rank in the residue field certifies full real rank.
    assert pow(3, 5, 11) == 1 and 3 != 1
    factors = np.array([(2-pow(3, i, 11)-pow(3, -i, 11)) % 11 for i in range(5)])
    columns = sorted({min(orbit(v)) for v in WORDS[1:]})
    mat = np.column_stack([
        factors[dots[reps][:, [INDEX[v] for v in set(orbit(u))]]].sum(axis=1) % 11
        for u in columns])
    assert mat.shape == (72, 72)
    for j in range(72):
        i = j + np.flatnonzero(mat[j:, j])[0]
        mat[[i, j]] = mat[[j, i]]
        mat[j] = mat[j] * pow(int(mat[j, j]), -1, 11) % 11
        mat[j+1:] = (mat[j+1:]-mat[j+1:, j, None]*mat[j]) % 11


def calibrations():
    lifts = {k: lift(k) for k in Q}
    for (i, j), m in lifts.items():
        assert m@m == LIFT_COSTS[i][j]
        assert np.array_equal(-m, lifts[neg((i, j))])
        assert not np.any((3*m - np.array([i, j]) @ CYCLES) % 5)
        div = [0]*4
        for (a, b), x in zip(EDGES, m):
            div[a] += x
            div[b] -= x
        assert not any(div)
    return np.array([exp(-.06*(lifts[k[:2]]@lifts[k[:2]])) for k in WORDS])


def table(mu, reps, D, kernel):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["k0", "k1", "l0", "l1", "signal_id", "measure", "timing_only",
                     "calibration_id", "r_k", "s_k", "r_l", "s_l", "C", "D", "L", "A"])
    for i, (v, ref, cost) in enumerate(zip(WORDS, D, kernel @ mu)):
        k, ell = v[:2], v[2:]
        m, n = lift(k), lift(ell)
        writer.writerow([*v, reps[i], int(i == reps[i] and i != 0), int(i in BASIS),
                         Q.index(min(k, neg(k))), *m[3:], *n[3:], m@m,
                         *(f"{x:.11g}" for x in (ref, cost, ref*exp(-cost)))])
    return out.getvalue()


def check_noise(kernel, D, reps, cal):
    # Every single orbit at the floor and saturated, plus empty and mixed.
    orbits = sorted({min(orbit(v)) for v in WORDS[1:]})
    laws = [law([]), law([((1, 0, 0, 0), .05), ((0, 1, 1, 2), .02)])]
    for v in orbits:
        laws.extend([law([(v, FLOOR)]), law([(v, 1/len(set(orbit(v))))])])
    mu = np.stack(laws)
    L = mu @ kernel.T
    A = D * np.exp(-L)
    assert np.max(abs(A-A[:, reps])) < 1e-13
    timing = np.any(mu[:, [v[2:] != ZERO for v in WORDS]] > 0, axis=1)
    gap = 1-exp(-A1/10)
    assert np.all((1-A[timing][:, BASIS]).max(axis=1) >= gap-1e-13)
    assert np.all(A[~timing][:, BASIS] == 1)
    assert D.min()*exp(-A2)*tanh(TARGET/2) > ETA and gap/4 > .016
    assert .26*(1-(1+2*exp(-A1/10)+2*exp(-A2/10))/5) > .0241
    worst = 0.
    signs = 1 - 2*(np.arange(len(WORDS)) % 3 == 0)
    for pattern in (np.zeros_like(signs), np.ones_like(signs), signs):
        for sign in (-1, 1):
            signal = A[:, reps]+sign*ETA*pattern[reps]
            reference = D-sign*ETA*pattern[cal]
            costs = -np.log(signal/reference)
            costs[:, 0] = 0
            assert abs(costs-L).max() <= TARGET
            rates = -np.fft.ifftn(costs.reshape(-1, 5, 5, 5, 5), axes=(1, 2, 3, 4))
            rates = rates.reshape(mu.shape)
            rates[:, 0] = 0
            assert np.max(abs(rates.imag)) < 1e-13
            err = abs(rates-mu).max()
            worst = max(worst, err)
            assert err <= (TARGET if pattern.any() else 1e-13)
            assert np.array_equal(rates.real > FLOOR/2, mu > 0)
            assert np.array_equal((reference[BASIS]-signal[:, BASIS]).max(axis=1) > gap/2, timing)
    print(f"{len(laws)} laws, exact and 4 error patterns, worst observed rate error {worst:.8g}.")


def check_indistinguishability(kernel):
    # Every single pair, even with a terminal charge, admits both classes.
    # Marginalize the timing orbit on w, removing the invisible zero.
    for ell in Q:
        a, b = ell
        u = (-b % 5, a) if ell != ZERO else (1, 0)
        timed = law([(ZERO+u, FLOOR)])
        spatial = np.zeros_like(timed)
        for v, mass in zip(WORDS, timed):
            if v[:2] != ZERO:
                spatial[INDEX[v[:2]+ZERO]] += mass
        validate(spatial)
        assert abs(kernel[[INDEX[k+ell] for k in Q]] @ (timed-spatial)).max() < 1e-13


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rates", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--out", type=Path)
    group.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.rates and not args.out:
        parser.error("supply --out for a custom law")
    dots = np.array(WORDS) @ np.array(WORDS).T % 5
    kernel = np.array([0, A1, A2, A2, A1])[dots]
    reps = np.array([INDEX[min(orbit(v, True))] for v in WORDS])
    cal = np.array([Q.index(min(k[:2], neg(k[:2]))) for k in WORDS])
    assert len(set(cal)) == 13 and set(reps[BASIS]) == set(BASIS)
    exact_rank(dots, sorted(set(reps)-{0}))
    D = calibrations()
    print(f"625 labels, orbit matrix rank 72 mod 11, 13 calibrations, minimum {min(D):.8g}.")
    check_noise(kernel, D, reps, cal)
    check_indistinguishability(kernel)
    mu = parse(args.rates) if args.rates else law([((1, 0, 0, 0), .05), ((0, 1, 1, 2), .02)])
    result = table(mu, reps, D, kernel)
    if args.out or args.write:
        (args.out or ARCHIVE).write_text(result)
    else:
        assert result == ARCHIVE.read_text()
        print("Archived table agrees.")


if __name__ == "__main__":
    main()
