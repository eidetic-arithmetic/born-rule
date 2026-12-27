"""Exact arithmetic for unary-skew.md."""

from check_vector_extreme import add, neg, rotated_gate, scale


# The two families are X and Y=D X. A capital letter in the table
# denotes the positive label. Lower case denotes its negative.
# The suffix is the exponent of theta. The first two entries are
# the rotated inputs, the remaining three are the actual outputs.
TABLE = (
    ("X0", "X0", "X0", "X0", "-"),
    ("X2", "X3", "-", "Y0", "x4"),
    ("X0", "X2", "x1", "X4", "y0"),
    ("X1", "X4", "y0", "Y2", "x7"),
    ("Y0", "X3", "X6", "x1", "X6"),
    ("Y0", "X4", "X5", "X3", "X3"),
    ("Y0", "X5", "X2", "X6", "x5"),
)


def table_checks():
    one = (1, 0, 0)
    d = add(scale(one, 3), scale(one, 2))

    def value(code):
        if code == "-":
            return 0, 0, 0
        letter, exponent = code
        base = one if letter.upper() == "X" else d
        return scale(base, int(exponent), 1 if letter.isupper() else -1)

    for row in TABLE:
        a, b, *outputs = map(value, row)
        assert rotated_gate(a, b) == tuple(outputs), row
    return len(TABLE)


def pencil(t, odd, cross):
    # Present each family by four powers in each R-eigenspace.
    # For odd dimension J=-I acts by R and for even dimension by I.
    def powers(sign):
        m = [[int(i == j) for i in range(4)] for j in range(4)]
        for k in range(14):
            if sign == -1 and odd:
                m.append([t*a-b+c for a, b, c in zip(m[k], m[k+2], m[k+3])])
            else:
                m.append([sign*t*a-b-c for a, b, c in zip(m[k], m[k+2], m[k+3])])
        return m

    p, m = powers(1), powers(-1)
    indices = [(i, j) for i in range(8) for j in range(i+1, 16)
               if (i//4+j//4) % 2 == cross]

    def vector(code, k, slot=None):
        if code == "-":
            return [0]*16
        name, exponent = code
        j = k+int(exponent)
        sign = -1 if odd and name.islower() else 1
        plus, minus = p[j], m[j]
        if slot is not None:
            # Multiply both input vectors by t in odd dimension.
            if odd:
                plus = [t*a for a in plus]
                if slot == "S":
                    minus = [-a+b+c for a, b, c in zip(m[j+2], m[j+3], m[j+4])]
                else:
                    minus = [-t*a for a in minus]
            else:
                minus = [-a for a in minus]
        v = plus+[sign*a for a in minus]
        return v+[0]*8 if name.upper() == "X" else [0]*8+v

    def row(k, u, v, a, b, c):
        inputs = add(vector(u, k, "S"), vector(v, k, "R"))
        outputs = add(add(vector(a, k), vector(b, k)), vector(c, k))
        return [inputs[i]*outputs[j]-inputs[j]*outputs[i] for i, j in indices]

    for k in range(4 if odd else 8):
        if odd:
            for u, v, a, b, c in TABLE:
                yield row(k, u, v, a, b, c)
                yield row(k, v, u, b, a, c.swapcase())
        else:
            for entry in TABLE[1:]:
                yield row(k, *entry)
            if cross:
                yield row(k, *TABLE[0])


def minor_indices(odd, cross):
    size = 44+4*cross
    if not odd:
        return [list(range(start, start+size)) for start in (0, 1)]
    base = [i for i in range(52) if i % 14 != 1]
    if not cross:
        base = [i for i in base if i not in (45, 47, 49, 51)]
    alternate = [i for i in base if i >= 5]
    alternate.extend(range(52, 56 if cross else 53))
    if not cross:
        alternate.extend((45, 47, 49))
    assert len(base) == len(alternate) == size
    return base, sorted(alternate)


def determinant(rows):
    # Fraction-free Gaussian elimination with exact integer division.
    a = [row[:] for row in rows]
    n, denominator, sign = len(a), 1, 1
    for i in range(n-1):
        if a[i][i] == 0:
            pivot = next((j for j in range(i+1, n) if a[j][i]), None)
            if pivot is None:
                return 0
            a[i], a[pivot] = a[pivot], a[i]
            sign = -sign
        row = a[i]
        for other in a[i+1:]:
            old = other[i]
            for j in range(i+1, n):
                other[j] = (other[j]*row[i]-old*row[j])//denominator
        denominator = row[i]
    return sign*a[-1][-1]


def interpolate(values, variable):
    from sympy import Poly, QQ, Rational
    result = Poly(0, variable, domain=QQ)
    basis = Poly(1, variable, domain=QQ)
    for i in range(len(values)):
        result += basis.mul_ground(values[0])
        basis = (basis*Poly(variable-i, variable, domain=QQ)).mul_ground(Rational(1, i+1))
        values = [b-a for a, b in zip(values, values[1:])]
    return result


def degree_checks():
    """Check every row at enough consecutive points to expose top differences."""
    highest = []
    for odd in (False, True):
        for cross in (0, 1):
            entries = [[a for row in pencil(t, odd, cross) for a in row]
                       for t in range(9)]
            degree = -1
            while any(map(any, entries)):
                degree += 1
                entries = [[b-a for a, b in zip(left, right)]
                           for left, right in zip(entries, entries[1:])]
            assert degree <= (5 if odd else 6)
            highest.append(degree)
    return highest


def check_minors():
    from sympy import Poly, QQ, symbols
    t = symbols("t")
    for odd, cross, expected in (
        (False, 0, t**56*(t**2-1)**3),
        (False, 1, t**52),
        (True, 0, t**52*(t-1)**3),
        (True, 1, t**50),
    ):
        choices = minor_indices(odd, cross)
        samples = [[], []]
        # Each entry has degree at most six (five in odd dimension).
        for point in range((5 if odd else 6)*(44+4*cross)+1):
            matrix = list(pencil(point, odd, cross))
            for values, index in zip(samples, choices):
                values.append(determinant([matrix[i] for i in index]))
        first, second = [interpolate(v, t) for v in samples]
        assert first.gcd(second).monic() == Poly(expected, t, domain=QQ)
        print("Dimension odd:", odd, "cross:", cross, "minor degrees:",
              first.degree(), second.degree(), "monic gcd:", expected, flush=True)


if __name__ == "__main__":
    import sys
    print("Arithmetic gate rows:", table_checks())
    print("Maximum row-entry degrees:", degree_checks())
    if "--minors" in sys.argv:
        check_minors()
