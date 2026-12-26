"""Verify the Gram relation and integral determinants of the noncentral gate."""

ZERO, ONE, ALPHA = (0, 0, 0), (1, 0, 0), (0, 1, 0)


def add(*values):
    return tuple(map(sum, zip(*values)))


def scale(scalar, value):
    return tuple(scalar * coefficient for coefficient in value)


def multiply(left, right):
    coefficients = [0] * 5
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            coefficients[i + j] += a * b
    for i in (4, 3):
        coefficients[i - 1] += 2 * coefficients[i]
        coefficients[i - 3] += coefficients[i]
    return tuple(coefficients[:3])


def power(value, exponent):
    result = ONE
    for _ in range(exponent):
        result = multiply(result, value)
    return result


def norm(value):
    columns = [multiply(value, power(ALPHA, i)) for i in range(3)]
    (a, b, c), (d, e, f), (g, h, i) = zip(*columns)
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


BETA = add(power(ALPHA, 2), scale(-2, ALPHA))
TRACE = add(scale(2, ONE), scale(-1, ALPHA))


def embedded(value):
    # Write the image in the basis 1,z, where z^2 = TRACE*z - BETA.
    a, b, c = value
    return add(scale(a, ONE), scale(-c, BETA)), add(scale(b, ONE), scale(c, TRACE))


def conjugate(value):
    a, b = value
    return add(a, multiply(b, TRACE)), scale(-1, b)


def multiply_embedded(left, right):
    a, b = left
    c, d = right
    bd = multiply(b, d)
    return (
        add(multiply(a, c), scale(-1, multiply(bd, BETA))),
        add(multiply(a, d), multiply(b, c), multiply(bd, TRACE)),
    )


def gram_entry(matrix, i, j):
    products = [
        multiply_embedded(conjugate(embedded(row[i])), embedded(row[j])) for row in matrix
    ]
    return tuple(add(*coefficients) for coefficients in zip(*products))


def determinant(matrix):
    (a, b), (c, d) = matrix
    return add(multiply(a, d), scale(-1, multiply(b, c)))


def check_gate():
    a2, a3, a4, a5, a6 = (power(ALPHA, n) for n in range(2, 7))
    pure = ((a3, ZERO), (ZERO, a6))
    mixed = (
        ((a3, a4), (a5, a5)),
        ((a3, ZERO), (a4, a3)),
        ((ZERO, add(ONE, a2)), (a2, ZERO)),
    )
    assert multiply(ALPHA, BETA) == ONE
    assert add(power(BETA, 3), scale(2, BETA)) == ONE
    assert add(TRACE, power(BETA, 2)) == ZERO
    assert [norm(determinant(matrix)) for matrix in (pure, *mixed)] == [1, -2, 1, -2]

    mixed_diagonal = (BETA, add(BETA, power(BETA, 4)))
    for i in range(2):
        for j in range(2):
            mixed_gram = tuple(
                add(*coefficients)
                for coefficients in zip(*(gram_entry(matrix, i, j) for matrix in mixed))
            )
            assert mixed_gram == (mixed_diagonal[i] if i == j else ZERO, ZERO)
            pure_gram = gram_entry(pure, i, j)
            total_gram = tuple(add(a, scale(2, b)) for a, b in zip(pure_gram, mixed_gram))
            assert total_gram == (ONE if i == j else ZERO, ZERO)

    assert all(matrix[0][1] != ZERO or matrix[1][0] != ZERO for matrix in mixed)
    assert mixed[1][0][1] == ZERO and mixed[1][1][0] == a4


if __name__ == "__main__":
    check_gate()
    print("Exact Gram and determinant checks passed for the eight-output noncentral gate.")
