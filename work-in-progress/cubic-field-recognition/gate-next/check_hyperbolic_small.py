"""Exact check for the ten-output mixed cubic gate."""

from itertools import product
from operator import xor


ZERO, ONE, BETA, BETA_SQUARED = (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)
ALPHA = (2, 0, 1)


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def scale(n, x):
    return tuple(n * a for a in x)


def mul(x, y):
    coefficients = [0] * 5
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            coefficients[i + j] += a * b
    for i in (4, 3):
        coefficients[i - 3] += coefficients[i]
        coefficients[i - 2] -= 2 * coefficients[i]
    return tuple(coefficients[:3])


def power(x, n):
    value = ONE
    for _ in range(n):
        value = mul(value, x)
    return value


def adjugate(x):
    # First column of the adjugate of multiplication by x.
    _, b, c = zip(x, mul(x, BETA), mul(x, BETA_SQUARED))
    return b[1] * c[2] - b[2] * c[1], b[2] * c[0] - b[0] * c[2], b[0] * c[1] - b[1] * c[0]


def norm(x):
    n, y, z = mul(x, adjugate(x))
    assert (y, z) == (0, 0)
    return n


def constants(rows):
    return tuple(tuple(scale(x, ONE) for x in row) for row in rows)


def matrix_scale(x, matrix):
    return tuple(tuple(mul(x, a) for a in row) for row in matrix)


def matrix_mul(left, right, plus=add, times=mul):
    return tuple(
        tuple(plus(times(a, x), times(b, y)) for x, y in zip(*right)) for a, b in left
    )


def matrix_sum(left, right):
    return tuple(tuple(add(x, y) for x, y in zip(a, b)) for a, b in zip(left, right))


def determinant(matrix):
    (a, b), (c, d) = matrix
    return add(mul(a, d), scale(-1, mul(b, c)))


def reduction(matrix, degree):
    def reduce_entry(entry):
        a, b, c = entry
        if degree == 1:
            return (a + b + c) % 2
        # In F_4, alpha is encoded by 2, beta = alpha^2 by 3.
        return (a % 2) ^ (3 * (b % 2)) ^ (2 * (c % 2))

    return tuple(tuple(reduce_entry(x) for x in row) for row in matrix)


def residue_mul(x, y):
    value = (x if y & 1 else 0) ^ (x << 1 if y & 2 else 0)
    return value ^ 0b111 if value & 0b100 else value


def image(matrix, degree):
    return {
        tuple(residue_mul(a, x) ^ residue_mul(b, y) for a, b in matrix)
        for x, y in product(range(2**degree), repeat=2)
    }


def reduced_algebra_dimension(identity, generators):
    def encode(pair):
        linear, quadratic = pair
        return sum(x << i for i, x in enumerate(a for row in linear for a in row)) + sum(
            x << (4 + 2 * i) for i, x in enumerate(a for row in quadratic for a in row)
        )

    pending = [tuple(reduction(identity, d) for d in (1, 2))]
    generators = [tuple(reduction(matrix, d) for d in (1, 2)) for matrix in generators]
    basis = {}
    while pending:
        pair = pending.pop()
        vector = encode(pair)
        while vector:
            lead = vector.bit_length() - 1
            if lead not in basis:
                basis[lead] = vector
                for generator in generators:
                    pending.append(tuple(matrix_mul(a, b, xor, residue_mul) for a, b in zip(pair, generator)))
                break
            vector ^= basis[lead]
    return len(basis)


def check_gate():
    identity = constants(((1, 0), (0, 1)))
    w = constants(((0, -1), (1, -1)))
    metric = constants(((2, -1), (-1, 2)))
    f_matrix = constants(((1, -1), (1, -3)))
    rotations = (identity, w, matrix_mul(w, w))
    assert matrix_mul(w, rotations[-1]) == identity
    assert matrix_mul(matrix_mul(tuple(zip(*w)), metric), w) == metric
    assert mul(ALPHA, BETA) == ONE and norm(ALPHA) == 1
    assert all(x**3 - 2 * x**2 - 1 != 0 for x in (-1, 1))
    assert -4 * 2**3 - 27 == -59

    r, f = (1, -1, -1), (88, 18, 40)
    b = ((ONE, add(ONE, scale(-1, r))), (r, add(ONE, scale(-3, r))))
    assert determinant(b) == (0, -1, 1) and norm(determinant(b)) == -2
    assert norm(f) == 8 and adjugate(f) == (-8, 16, 4)
    assert norm(r) == 4 and adjugate(r) == (10, 2, 4)
    trace_pair_r = add(adjugate(add(ONE, r)), scale(-1, adjugate(r)), scale(-1, ONE))
    assert trace_pair_r == (6, 1, 1)

    def quadratic_form(matrix):
        return add(matrix[0][0], mul(matrix[1][1], adjugate(r)), mul(matrix[0][1], trace_pair_r))

    cross = matrix_mul(metric, f_matrix)
    assert cross == tuple(zip(*cross))
    q11 = quadratic_form(metric)
    q12 = quadratic_form(cross)
    q22 = quadratic_form(matrix_mul(tuple(zip(*f_matrix)), cross))
    gram = ((q11, q12), (q12, q22))
    rotated_grams = [matrix_mul(matrix_mul(tuple(zip(*rotation)), gram), rotation) for rotation in rotations]
    desired = (91, 18, 40)
    assert matrix_sum(matrix_sum(*rotated_grams[:2]), rotated_grams[2]) == matrix_scale(desired, metric)
    assert add(power(BETA, 9), scale(2, mul(power(BETA, 7), desired)), scale(2, adjugate(f))) == ONE

    pure = matrix_scale(power(ALPHA, 9), w)
    directions = [matrix_scale(power(ALPHA, 7), matrix_mul(b, rotation)) for rotation in rotations]
    letters = directions + [matrix_scale(f, identity)]
    assert matrix_mul(pure, matrix_mul(pure, pure)) == matrix_scale(power(ALPHA, 27), identity)
    assert abs(norm(determinant(pure))) == 1
    assert [abs(norm(determinant(matrix))) for matrix in letters] == [2, 2, 2, 64]
    assert matrix_mul(pure, directions[0]) != matrix_mul(directions[0], pure)
    assert matrix_mul(*directions[:2]) != matrix_mul(*reversed(directions[:2]))

    assert reduced_algebra_dimension(identity, [pure] + letters) == 12
    assert reduction(directions[0], 1) == ((1, 0), (1, 0))
    assert reduction(directions[0], 2) == ((2, 2), (0, 2))
    pure_powers = (identity, pure, matrix_mul(pure, pure))
    all_images = [
        tuple(image(reduction(matrix_mul(return_power, matrix), d), d) for d in (1, 2))
        for return_power, matrix in product(pure_powers, letters)
    ]
    local_vectors = [set(product(range(2**d), repeat=2)) for d in (1, 2)]
    for first, second in product(*local_vectors):
        assert any(first in first_image and second in second_image for first_image, second_image in all_images)
    for first_image, second_image in all_images:
        assert first_image != local_vectors[0] or second_image != local_vectors[1]

    # The scalar return conserves the same metric and leaves one joint obstruction.
    scalar_return = matrix_scale(power(ALPHA, 9), identity)
    assert matrix_mul(matrix_mul(tuple(zip(*pure)), metric), pure) == matrix_mul(
        matrix_mul(tuple(zip(*scalar_return)), metric), scalar_return
    )
    assert reduction(scalar_return, 1) == ((1, 0), (0, 1))
    assert all((1, 0) not in image(reduction(matrix, 1), 1) for matrix in letters)


if __name__ == "__main__":
    check_gate()
    print("Checked four mixed maps, all local directions at two, and the scalar-return obstruction.")
