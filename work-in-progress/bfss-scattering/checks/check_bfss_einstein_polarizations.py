"""Cubic invariance and exact soft restriction ranks at four points."""
from itertools import combinations_with_replacement as pairs

import sympy as sp


def cubic():
    x, y = sp.symbols("x:3"), sp.symbols("y:3")
    z = [a*b for a, b in zip(x, y)]
    monomials = [i*j for i, j in pairs(z, 2)]
    lam = sp.Symbol("lam")
    coeff = []
    for i in range(3):
        j, k = (i+1) % 3, (i+2) % 3
        sub = {x[j]: x[j]+lam*y[k], x[k]: x[k]-lam*y[j]}
        assert (sum(z).subs(sub)-sum(z)).expand() == 0
        cols = [sp.Poly((t.subs(sub)-t).expand(), *x, *y, lam).as_dict()
                for t in monomials]
        coeff.extend([[d.get(m, 0) for d in cols] for m in
                      set().union(*(set(d) for d in cols))])
    assert sp.Matrix(coeff).rank() == len(monomials)-1


def quartic():
    variables = sp.symbols("y:8")
    Y = []
    for j in range(4):
        a, b = variables[2*j:2*j+2]
        row = [a, b, -a-b]
        row.insert(j, sp.S.Zero)
        Y.append(row)
    cols = [v*w for v, w in pairs(variables, 2)]
    rows = []
    for i in range(4):
        replacements = {}
        for j in range(4):
            if i != j:
                form = Y[j][i]
                val = sorted(form.free_symbols, key=str)[0]
                replacements[val] = sp.solve(form, val)[0]
        data = [sp.Poly(v.xreplace(replacements), *variables).as_dict() for v in cols]
        rows.extend([[d.get(m, 0) for d in data] for m in
                     set().union(*(set(d) for d in data))])
    rank = sp.Matrix(rows).rank()
    assert rank == len(cols) == 36
    return rank


if __name__ == "__main__":
    cubic()
    print("Cubic invariant dimension 1, joint four-point soft restriction rank", quartic())
