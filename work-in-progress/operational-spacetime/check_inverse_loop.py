"""Read a hidden metric through triangular transport. No direct angle oracle."""
from decimal import Decimal as D, getcontext
from functools import cache
from itertools import product

from check_detours import dot, add, sub, mul
from check_networks import matmul, trace, transpose

getcontext().prec = 160
tiny = D("1e-65")


def basis(n):
    return tuple(tuple(D(i == j) for j in range(n)) for i in range(n))


def solve(matrix, column):
    a = [list(u)+[v] for u, v in zip(matrix, column)]
    for i in range(len(a)):
        h = max(range(i, len(a)), key=lambda j: abs(a[j][i]))
        a[i], a[h] = a[h], a[i]
        assert abs(a[i][i]) > tiny
        a[i] = [x/a[i][i] for x in a[i]]
        for j in range(len(a)):
            if i != j:
                a[j] = list(sub(a[j], mul(a[j][i], a[i])))
    return tuple(row[-1] for row in a)


def form(u, v):
    return u[0]*v[0]-dot(u[1:], v[1:])


def carry(w, u, v):
    assert abs(form(w, u)) < tiny
    return sub(w, mul(form(w, v)/(1+form(u, v)), add(u, v)))


def instrument(columns, beta):
    d = len(columns[0])
    o, *directions = basis(d+1)

    def unit(x):
        v = (1+dot(beta, x),)+tuple(dot(x, row) for row in transpose(columns))
        assert form(v, v) > 0 and v[0] > 0
        return mul(1/form(v, v).sqrt(), v)

    @cache
    def reply(x, y, twice=False):
        u, v = unit(x), unit(y)
        def around(z):
            answer = carry(carry(carry(z, o, u), u, v), v, o)
            assert abs(answer[0]) < tiny
            return answer[1:]
        matrix = transpose([around(z) for z in directions])
        if twice:
            matrix = matmul(matrix, matrix)
        return trace(matrix)/d
    return reply


def learn(p, reply):
    for i in range(2*p-3):
        t = Q(i+1, 2*p)
        x = tuple(t**j/p for j in range(p))
        y = tuple(j*t**(j-1)/(p*p) for j in range(p))
        h = 1-reply(x, y)
        if h > tiny:
            break
    else:
        return None
    k = 4-(1-reply(x, y, True))/h
    d = round(k/h)
    assert abs(d-k/h) < tiny

    @cache
    def read(z):
        # Try either independent guard, then handle time-only counters.
        for guard in (x, y):
            if 1-reply(z, guard) > tiny:
                break
        else:
            return read(add(z, x))[0]-read(x)[0], D(0)
        data, rhs = [], []
        for q in map(D, range(1, 5)):
            r = (1-reply(mul(1/q, z), guard))*d
            s = (4/r-1).sqrt()
            data.append((s*s, s, D(1), -q))
            rhs.append(s*q)
        a, second, constant, e = solve(data, rhs)
        b = second-a*e
        c = constant-b*e
        assert a > 0 and c > 0
        return a*e-b, 4*a*c

    vectors = basis(p)
    kept, table, tilt = [], {}, []
    for i, z in enumerate(vectors):
        b, length = read(z)
        tilt.append(b)
        table[i, i] = length
        for j in kept:
            value = (read(add(z, vectors[j]))[1]-length-table[j, j])/2
            table[i, j] = table[j, i] = value
        gram = [[table[j, m] for m in kept] for j in kept]
        coords = solve(gram, [table[i, j] for j in kept])
        residual = length-dot(coords, [table[i, j] for j in kept])
        for k in set(range(i))-set(kept):
            table[i, k] = table[k, i] = dot(coords, [table[j, k] for j in kept])
        if residual > tiny:
            # An earlier dependent column can still pair with the new
            # direction via its known projection onto the previous span.
            kept.append(i)
        else:
            assert abs(residual) < tiny
    assert len(kept) == d
    return tilt, table


def Q(a, b):
    return D(a)/b


def replay(d):
    e = basis(d)
    columns = [(D(0),)*d, e[0], mul(2, e[0]), *e[1:],
               tuple(D(j+1) for j in range(d)), add(e[0], e[-1])]
    columns = [mul(Q(1, 100), v) for v in columns]
    p = len(columns)
    beta = [Q(2*j-3, 80) for j in range(p)]
    reply = instrument(columns, beta)
    result = learn(p, reply)
    if d == 1:
        assert result is None
    else:
        tilt, table = result
        assert max(map(abs, sub(tilt, beta))) < tiny
        assert max(abs(table[i, j]-dot(columns[i], columns[j]))
                   for i, j in product(range(p), repeat=2)) < tiny
    print("rank", d, "inputs", p, "scalar reads", reply.cache_info().misses)


if __name__ == "__main__":
    for d in range(1, 6):
        replay(d)
    print("trivial loops or full recovery of tilts and Gram matrices to 65 decimal places")
