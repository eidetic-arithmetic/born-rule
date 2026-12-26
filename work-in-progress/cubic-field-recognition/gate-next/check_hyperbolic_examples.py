"""Check the two gates in hyperbolic-examples.md with exact arithmetic."""

from itertools import product


TRACE = 2048
ZERO, ONE, ALPHA, ALPHA_SQUARED = (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)
BETA = (0, -TRACE, 1)
C = (
    ZERO,
    (-1, 0, 0),
    (0, -1, 0),
    (0, 0, -1),
    (1, -1, 0),
    (0, 1, -1),
    (-1, 0, 1),
    (1, 1, 1),
)
FILLER_DIGITS = {
    2: (0, 0, 2, 1, 2, 3, 3, 3),
    3: (0, 0, 2, 1, 2, 3, 3, 3),
    4: (0, 0, 2, 3, 3),
}


def add(*xs):
    return tuple(sum(entries) for entries in zip(*xs))


def scale(n, x):
    return tuple(n * entry for entry in x)


def mul(x, y):
    coefficients = [0] * 5
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            coefficients[i + j] += a * b
    for i in (4, 3):
        coefficients[i - 1] += TRACE * coefficients[i]
        coefficients[i - 3] += coefficients[i]
    return tuple(coefficients[:3])


def power(x, n):
    result = ONE
    for _ in range(n):
        result = mul(result, x)
    return result


def evaluate(coefficients):
    return add(*(scale(c, power(BETA, j)) for j, c in enumerate(coefficients)))


def norm(x):
    a, b, c = tuple(zip(*(mul(x, basis) for basis in (ONE, ALPHA, ALPHA_SQUARED))))
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def diagonal(x, y):
    return ((x, ZERO), (ZERO, y))


IDENTITY = diagonal(ONE, ONE)
REFLECTION = diagonal(ONE, scale(-1, ONE))
SWAP = ((ZERO, ONE), (ONE, ZERO))
B0 = diagonal(ONE, scale(2, ONE))


def matrix_scale(x, matrix):
    return tuple(tuple(mul(x, entry) for entry in row) for row in matrix)


def matrix_subtract(left, right):
    return tuple(
        tuple(add(x, scale(-1, y)) for x, y in zip(a, b)) for a, b in zip(left, right)
    )


def matrix_mul(left, right):
    return tuple(
        tuple(add(*(mul(x, y) for x, y in zip(row, col))) for col in zip(*right))
        for row in left
    )


def determinant(matrix):
    (a, b), (c, d) = matrix
    return add(mul(a, d), scale(-1, mul(b, c)))


def mixed_matrix(a, b, right):
    left = ((add(ONE, mul(a, b)), scale(2, a)), (b, scale(2, ONE)))
    return matrix_scale(ALPHA, matrix_mul(left, right))


def conjugate_product(x, y):
    # Represent tau(a+b*alpha+c*alpha^2) as p+q*z, z=tau(alpha).
    # The other nonreal root is TRACE-alpha-z, and their product is BETA.
    a, b, c = x
    d, e, f = y
    theta = (TRACE, -1, 0)
    p, q = add(scale(a, ONE), scale(-c, BETA)), add(scale(b, ONE), scale(c, theta))
    r, s = add(scale(d, ONE), scale(-f, BETA)), add(scale(e, ONE), scale(f, theta))
    return add(mul(p, r), mul(mul(theta, q), r), mul(BETA, mul(q, s))), add(
        mul(p, s), scale(-1, mul(q, r))
    )


def check_hermitian_sum(matrices, scalar):
    for i, j in product(range(2), repeat=2):
        coefficients = [
            conjugate_product(row[i], row[j]) for matrix in matrices for row in matrix
        ]
        constant, linear = tuple(add(*part) for part in zip(*coefficients))
        assert constant == (scalar if i == j else ZERO)
        assert linear == ZERO


def residue(x, degree):
    a, b, c = x
    if degree == 1:
        return (a + b + c) % 2
    # Encode 1, alpha and alpha^2 = alpha + 1 by 1, 2 and 3.
    return (a % 2) ^ (2 * (b % 2)) ^ (3 * (c % 2))


def residue_mul(x, y):
    # This also handles F_2, the subfield {0, 1} of F_4.
    result = (x if y & 1 else 0) ^ (x << 1 if y & 2 else 0)
    return result ^ 0b111 if result & 0b100 else result


def residue_image(matrix, degree):
    reduced = tuple(tuple(residue(x, degree) for x in row) for row in matrix)
    return frozenset(
        tuple(residue_mul(a, x) ^ residue_mul(b, y) for a, b in reduced)
        for x, y in product(range(2**degree), repeat=2)
    )


def scalar_fillers(digits):
    matrices = []
    for j, row in digits.items():
        for ell, multiplicity in enumerate(row):
            scalar = scale(2**ell, power(ALPHA, j))
            matrices.extend([diagonal(scalar, scalar)] * multiplicity)
    return matrices


def base_four_digits(n):
    digits = []
    while n:
        n, digit = divmod(n, 4)
        digits.append(digit)
    return tuple(digits)


def check_main_gate():
    assert mul(ALPHA, BETA) == ONE
    assert evaluate((-1, TRACE, 0, 1)) == ZERO
    assert norm(ALPHA) == 1
    # The only possible rational roots are +/-1. The discriminant is negative.
    assert all(x**3 - TRACE * x**2 - 1 != 0 for x in (-1, 1))
    assert -4 * TRACE**3 - 27 < 0

    assert add(*C) == ZERO
    for i, j in product(range(3), repeat=2):
        assert sum(c[i] * c[j] for c in C) == 4 * (i == j)
    assert {(residue(c, 1), residue(c, 2)) for c in C} == set(product(range(2), range(4)))

    right_maps = (IDENTITY, REFLECTION, SWAP, matrix_mul(REFLECTION, SWAP))
    mixed = [mixed_matrix(a, b, right) for a, b, right in product(C, C, right_maps)]
    fillers = scalar_fillers(FILLER_DIGITS)
    letters = mixed + fillers
    assert (len(mixed), len(fillers), len(letters)) == (256, 36, 292)
    assert {abs(norm(determinant(matrix))) for matrix in mixed} == {8}
    filler_determinants = {
        2 ** (6 * ell)
        for row in FILLER_DIGITS.values()
        for ell, multiplicity in enumerate(row)
        if multiplicity
    }
    assert {abs(norm(determinant(matrix))) for matrix in fillers} == filler_determinants

    pure = matrix_scale(power(ALPHA, 6), REFLECTION)
    central = matrix_mul(pure, pure)
    scalar = power(ALPHA, 12)
    assert central == diagonal(scalar, scalar)
    assert abs(norm(determinant(pure))) == 1
    m0 = mixed_matrix(ZERO, ZERO, IDENTITY)
    m0_swap = mixed_matrix(ZERO, ZERO, SWAP)
    m1 = mixed_matrix(ZERO, scale(-1, ONE), IDENTITY)
    m1_swap = mixed_matrix(ZERO, scale(-1, ONE), SWAP)
    assert matrix_mul(m0, m0_swap) != matrix_mul(m0_swap, m0)
    assert matrix_mul(pure, m0_swap) != matrix_mul(m0_swap, pure)
    e21 = matrix_subtract(m0, m1)
    e22 = matrix_subtract(m0_swap, m1_swap)
    e12 = matrix_subtract(m0_swap, matrix_scale(scale(2, ONE), e21))
    e11 = matrix_subtract(m0, matrix_scale(scale(2, ONE), e22))
    assert (e11, e12, e21, e22) == (
        ((ALPHA, ZERO), (ZERO, ZERO)),
        ((ZERO, ALPHA), (ZERO, ZERO)),
        ((ZERO, ZERO), (ALPHA, ZERO)),
        ((ZERO, ZERO), (ZERO, ALPHA)),
    )

    mixed_weight = (0, 992, 384, 416, 64, 32)
    target_weight = (0, 992, 65504, 65536, 1056, 32)
    for j, (target, contribution) in enumerate(zip(target_weight, mixed_weight)):
        assert target - contribution == sum(
            digit * 4**ell for ell, digit in enumerate(FILLER_DIGITS.get(j, ()))
        )
    check_hermitian_sum(mixed, evaluate(mixed_weight))
    check_hermitian_sum(letters, evaluate(target_weight))
    check_hermitian_sum([pure] + letters + letters, ONE)

    # A pair of independently normalized component residues models each local direction.
    images = [tuple(residue_image(matrix, d) for d in (1, 2)) for matrix in mixed]
    assert len(set(images)) == (2 + 1) * (4 + 1)
    for image in images:
        assert tuple(map(len, image)) == (2, 4)
    local_vectors = [tuple(product(range(2**d), repeat=2)) for d in (1, 2)]
    for first, second in product(*local_vectors):
        assert any(first in first_image and second in second_image for first_image, second_image in images)
    for matrix in letters:
        rotated = matrix_mul(pure, matrix)
        for degree in (1, 2):
            image = residue_image(matrix, degree)
            assert image == residue_image(rotated, degree)
            assert len(image) < 2 ** (2 * degree)
    return pure


def check_failed_gate(pure):
    directions = [matrix_scale(ALPHA, matrix) for matrix in (B0, matrix_mul(B0, SWAP))]
    digits = {
        j: base_four_digits(n)
        for j, n in enumerate((0, 972, 65504, 65536, 1056, 32))
        if n
    }
    assert all(row[0] == 0 for row in digits.values())
    letters = directions * 4 + scalar_fillers(digits)
    check_hermitian_sum([pure] + letters + letters, ONE)
    for matrix in letters:
        for degree in (1, 2):
            assert all(y == 0 for _, y in residue_image(matrix, degree))
            assert all(y == 0 for _, y in residue_image(matrix_mul(pure, matrix), degree))
    for degree in (1, 2):
        assert tuple(tuple(residue(x, degree) for x in row) for row in pure) == ((1, 0), (0, 1))


if __name__ == "__main__":
    check_failed_gate(check_main_gate())
    print("Checked 292 mixed letters, all 15 pairs of local lines, and a common bad direction for the second gate.")
