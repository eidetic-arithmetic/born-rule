#!/usr/bin/env python3
"""Exact nontracial certificates for a cycle of compact collar cuts."""

import argparse
from dataclasses import dataclass
from fractions import Fraction


def require(condition, message):
    if not condition:
        raise ValueError(message)


@dataclass(frozen=True)
class Poly:
    # A letter's second component is 0 if self-adjoint, 1 or -1 otherwise.
    terms: dict

    @classmethod
    def scalar(cls, number):
        number = Fraction(number)
        return cls({(): number} if number else {})

    @classmethod
    def symbol(cls, name, self_adjoint=False):
        return cls({((name, 0 if self_adjoint else 1),): Fraction(1)})

    def __add__(self, other):
        other = as_poly(other)
        terms = self.terms.copy()
        for word, coefficient in other.terms.items():
            terms[word] = terms.get(word, 0) + coefficient
        return Poly({word: coeff for word, coeff in terms.items() if coeff})

    __radd__ = __add__

    def __neg__(self):
        return Poly({word: -coeff for word, coeff in self.terms.items()})

    def __sub__(self, other):
        return self + -as_poly(other)

    def __rsub__(self, other):
        return as_poly(other) + -self

    def __mul__(self, other):
        other = as_poly(other)
        terms = {}
        for left, left_coefficient in self.terms.items():
            for right, right_coefficient in other.terms.items():
                word = left + right
                terms[word] = terms.get(word, 0) + left_coefficient * right_coefficient
        return Poly({word: coeff for word, coeff in terms.items() if coeff})

    __rmul__ = __mul__

    def star(self):
        return Poly({
            tuple((name, -orientation) for name, orientation in reversed(word)): coeff
            for word, coeff in self.terms.items()
        })

    def degree(self):
        return max((len(word) for word in self.terms), default=0)


def as_poly(value):
    return value if isinstance(value, Poly) else Poly.scalar(value)


def square(poly):
    return poly.star() * poly


class Certificate:
    """Verify a Hermitian free-polynomial identity with typed premises."""

    def __init__(self, *, ideal=(), vector=(), moment=(), upper=(), localizers=()):
        self.ideal = dict(ideal)
        self.vector = dict(vector)
        self.moment = dict(moment)
        self.upper = dict(upper)
        self.localizers = dict(localizers)  # label -> (Hermitian pencil, tested polynomials)
        self.identity = Poly.scalar(0)
        self.degree = 0
        for poly in (*self.moment.values(), *self.upper.values()):
            require(poly == poly.star(), "scalar premise must be Hermitian")
        for pencil, _ in self.localizers.values():
            require(pencil == pencil.star(), "localizing pencil must be Hermitian")

    def _add(self, poly, weight):
        self.identity += Fraction(weight) * poly
        if weight:
            self.degree = max(self.degree, poly.degree())

    def sos(self, poly, weight=1):
        require(weight >= 0, "SOS weight must be nonnegative")
        self._add(square(poly), weight)

    def operator_zero(self, label, left, right, weight=1):
        self._add(left * self.ideal[label] * right, weight)

    def vector_zero(self, label, test, weight=1):
        # The left ideal annihilates the cyclic vector. This symmetrization
        # gives a Hermitian expectation-zero term without using cyclicity.
        pairing = test.star() * self.vector[label]
        self._add(pairing + pairing.star(), Fraction(weight) / 2)

    def moment_zero(self, label, weight=1):
        # A scalar premise has no polynomial multiplier.
        self._add(self.moment[label], weight)

    def scalar_nonnegative(self, label, weight=1):
        require(weight >= 0, "scalar inequality weight must be nonnegative")
        self._add(self.upper[label], weight)

    def localizing_nonnegative(self, label, test_index, weight=1):
        require(weight >= 0, "localizer weight must be nonnegative")
        pencil, tests = self.localizers[label]
        test = tests[test_index]
        self._add(test.star() * pencil * test, weight)

    def check(self, target, level):
        target = as_poly(target)
        require(target == target.star(), "target must be Hermitian")
        if target != self.identity:
            raise ValueError(f"nonzero free-word residual: {(target - self.identity).terms}")
        require(max(self.degree, target.degree()) <= 2 * level, "insufficient word level")


@dataclass(frozen=True)
class Collar:
    error: Fraction
    total: Poly
    diffs: tuple
    mass: Poly
    projection: Poly
    return_operator: Poly
    readouts: tuple
    ward: dict
    weights: dict

    @classmethod
    def cycle(cls, cuts, error):
        require(cuts >= 3, "a cycle needs at least three cuts")
        require(error >= 0, "Ward error must be nonnegative")
        charges = tuple(Poly.symbol(f"q{index}", True) for index in range(cuts))
        mass = Poly.symbol("M", True)
        projection = Poly.symbol("P", True)
        return_operator = Poly.symbol("R")
        readouts = tuple(Poly.symbol(f"t{index}") for index in range(cuts))
        diffs = tuple(charges[(index + 1) % cuts] - charges[index] for index in range(cuts))
        ward = {}
        weights = {}
        for left_index, left in enumerate(charges):
            for right_index in range(left_index + 1, cuts):
                right = charges[right_index]
                edge = right_index == left_index + 1 or (left_index, right_index) == (0, cuts - 1)
                label = f"ward-{left_index}-{right_index}"
                ward[label] = mass + error - Fraction(1, 2) * (left * right + right * left)
                weights[label] = 6 if edge else 4
        return cls(error, sum(charges), diffs, mass, projection, return_operator, readouts, ward, weights)

    def certificate(self, deficit, budget, *, loss=None, fraction=None):
        require((loss is None) != (fraction is None), "supply exactly one return bound")
        require(deficit >= 0 and budget >= 0, "deficit and return budget must be nonnegative")
        require(loss is None or loss >= 0, "loss bound must be nonnegative")
        require(fraction is None or 0 <= fraction <= 1, "retained fraction must be in [0, 1]")

        projection = self.projection
        return_inputs = tuple(self.return_operator * diff for diff in self.diffs)
        outputs = tuple(projection * source for source in return_inputs)
        return_pencil = self.return_operator.star() * projection * self.return_operator
        difference_norm = sum(square(diff) for diff in self.diffs)
        return_norm = sum(source.star() * projection * source for source in return_inputs)
        upper = {**self.ward, "return budget": budget - sum(map(square, self.readouts))}
        localizers = {}
        retained = 1 if fraction is None else fraction
        budget_total = budget
        if loss is None:
            localizers["return compression"] = (return_pencil - fraction, self.diffs)
        else:
            upper["loss budget"] = loss - difference_norm + return_norm
            budget_total += loss

        certificate = Certificate(
            ideal=[("projector", projection * projection - projection)],
            vector=[(f"output-{index}", readout - output)
                    for index, (readout, output) in enumerate(zip(self.readouts, outputs))],
            moment=[("deficit measurement", self.mass + deficit)],
            upper=upper.items(),
            localizers=localizers.items(),
        )
        certificate.scalar_nonnegative("return budget")
        for index, (source, output, readout) in enumerate(zip(return_inputs, outputs, self.readouts)):
            certificate.vector_zero(f"output-{index}", readout + output)
            certificate.operator_zero("projector", source.star(), source)
            if loss is None:
                certificate.localizing_nonnegative("return compression", index)
        if loss is not None:
            certificate.scalar_nonnegative("loss budget")
        certificate.sos(self.total, 2 * retained)
        for label, weight in self.weights.items():
            certificate.scalar_nonnegative(label, retained * weight)
        scale = 2 * retained * len(self.diffs) ** 2
        certificate.moment_zero("deficit measurement", -scale)
        margin = budget_total - scale * (deficit - self.error)
        certificate.check(margin, level=3)
        return certificate, margin


def check_rational_model():
    """Evaluate the actual constraints in a finite nontracial vector state."""
    cuts = 3
    error = Fraction(1, 5)
    deficit = cuts + error
    fraction = Fraction(1, 4)
    lower_bound = 2 * cuts ** 3
    return_budget = fraction * lower_bound
    loss_budget = (1 - fraction) * lower_bound
    collar = Collar.cycle(cuts, error)
    size = 2 * cuts + 1
    matrix = {}
    matrix["M"] = tuple(tuple(-deficit * (row == col) for col in range(size)) for row in range(size))
    matrix["P"] = tuple(tuple(int(row == col and row != 0) for col in range(size)) for row in range(size))
    matrix["R"] = tuple(tuple(Fraction(int(1 <= col <= cuts and row == col + cuts), 2)
                               for col in range(size)) for row in range(size))
    for index in range(cuts):
        charge = [cuts * (position == index) - 1 for position in range(cuts)]
        elements = [[0] * size for _ in range(size)]
        for position, value in enumerate(charge, start=1):
            elements[position][0] = elements[0][position] = value
        matrix[f"q{index}"] = tuple(tuple(row) for row in elements)

        readout = [[0] * size for _ in range(size)]
        readout[0][cuts + 1] = 1  # Changes the operator while keeping its value on Ω.
        for position in range(cuts):
            difference = cuts * (((index + 1) % cuts == position) - (index == position))
            readout[1 + cuts + position][0] = Fraction(difference, 2)
        matrix[f"t{index}"] = tuple(tuple(row) for row in readout)

    omega = (1,) + (0,) * (size - 1)

    def act(poly, input_vector=omega):
        result = [0] * size
        for word, weight in poly.terms.items():
            vector = input_vector
            for name, orientation in reversed(word):
                operator = matrix[name]
                if orientation == -1:
                    operator = tuple(zip(*operator))
                vector = tuple(sum(x * y for x, y in zip(row, vector)) for row in operator)
            result = [previous + weight * coeff for previous, coeff in zip(result, vector)]
        return tuple(result)

    def moment(poly):
        return act(poly)[0]

    for kwargs in ({"loss": loss_budget}, {"fraction": fraction}):
        certificate, margin = collar.certificate(deficit, return_budget, **kwargs)
        require(margin == 0, "simplex did not saturate the return bound")
        zero = (0,) * size
        for relation in certificate.ideal.values():
            for index in range(size):
                basis = tuple(int(index == position) for position in range(size))
                require(act(relation, basis) == zero, "model violates projector identity")
        for relation in certificate.vector.values():
            require(act(relation) == zero, "model violates an output vector relation")
        off_state = tuple(int(position == cuts + 1) for position in range(size))
        require(any(act(relation, off_state) != zero for relation in certificate.vector.values()),
                "model did not distinguish vector relations from operator identities")
        for polynomial in certificate.moment.values():
            require(moment(polynomial) == 0, "model violates a scalar equality")
        for polynomial in certificate.upper.values():
            require(moment(polynomial) == 0, "model did not saturate a scalar inequality")
        for pencil, tests in certificate.localizers.values():
            for left in tests:
                for right in tests:
                    require(moment(left.star() * pencil * right) == 0, "model violates localizer")
    charge = Poly.symbol("q0", True)
    require(moment(charge * collar.projection * charge) == 6 and
            moment(collar.projection * charge * charge) == 0, "model state should be nontracial")
    check_total_susy_tensor_factor()
    print(f"Exact nontracial simplex model: M = {-deficit}, returned = {return_budget}, loss = {loss_budget}")
    print("All 16 nonzero total charges obey the exact SUSY algebra in the same model")


def check_total_susy_tensor_factor():
    """Exact Pauli words on eight qubits, represented by i^phase X^x Z^z."""
    identity = (0, 0, 0)

    def multiply(left, right):
        left_phase, left_x, left_z = left
        right_phase, right_x, right_z = right
        swaps = (left_z & right_x).bit_count()
        return (left_phase + right_phase + 2 * swaps) % 4, left_x ^ right_x, left_z ^ right_z

    charges = []
    for index in range(8):
        bit = 1 << index
        charges.extend([(0, bit, bit - 1), (1, bit, (bit - 1) | bit)])
    for index, charge in enumerate(charges):
        require(multiply(charge, charge) == identity, "Clifford generator must square to the unit")
        for other in charges[index + 1:]:
            left = multiply(charge, other)
            right = multiply(other, charge)
            require(left[1:] == right[1:] and (left[0] - right[0]) % 4 == 2,
                    "distinct Clifford generators should anticommute")
    # Q_alpha = Π_collar ⊗ gamma_alpha, H = I, Z = 0, G = 0.
    # Π_collar is +1 on the vacuum and returned basis and -1 on the input basis.


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cuts", type=int, default=4)
    parser.add_argument("--error", type=Fraction, default=Fraction(1, 5))
    parser.add_argument("--deficit", type=Fraction, default=Fraction(1))
    parser.add_argument("--budget", type=Fraction, default=Fraction(6))
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--loss", type=Fraction)
    options.add_argument("--fraction", type=Fraction)
    args = parser.parse_args()
    fraction = Fraction(1, 4) if args.loss is None and args.fraction is None else args.fraction

    collar = Collar.cycle(args.cuts, args.error)
    certificate, margin = collar.certificate(args.deficit, args.budget, loss=args.loss, fraction=fraction)
    print(f"Verified exact degree-{certificate.degree} free-word identity on {args.cuts} cuts")
    if margin < 0:
        print(f"Moment data are infeasible: sum of nonnegative expectations would equal {margin}")
    else:
        print(f"Certificate margin is {margin}, consistent with the necessary inequality")
    check_rational_model()


if __name__ == "__main__":
    main()
