import argparse
import hashlib
import json
from collections import Counter, deque
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import gcd
from pathlib import Path

import sympy as sp


variable = sp.Symbol('t')


@lru_cache(maxsize=None)
def continuant(index):
    if index == -1:
        return sp.Poly(0, variable)
    if index == 0:
        return sp.Poly(1, variable)
    return sp.Poly(variable, variable) * continuant(index - 1) - continuant(index - 2)


def transfer_polynomial(lengths, sign):
    denominators = [continuant(length - 1) for length in lengths]
    previous = [continuant(length - 2) for length in lengths]
    product = sp.prod(denominators)
    diagonal = sp.Poly(variable + sign, variable) * product
    off_diagonal = sp.Poly(0, variable)
    for index in range(3):
        other = sp.prod(denominators[position] for position in range(3) if position != index)
        diagonal -= previous[index] * other
        off_diagonal += other
    return (diagonal**2 - off_diagonal**2).exquo(product), product


def adjacency(lengths):
    neighbors = [set(), set()]
    for length in lengths:
        path = [0]
        for position in range(length - 1):
            path.append(len(neighbors))
            neighbors.append(set())
        path.append(1)
        for left, right in zip(path, path[1:]):
            neighbors[left].add(right)
            neighbors[right].add(left)
    return neighbors


def direct_polynomial(neighbors, sign):
    matrix = sp.zeros(len(neighbors))
    for vertex, adjacent in enumerate(neighbors):
        matrix[vertex, vertex] = -sign * (len(adjacent) - 2)
        for neighbor in adjacent:
            matrix[vertex, neighbor] = 1
    return matrix.charpoly(variable).as_poly()


def metric_dimension(neighbors):
    distances = []
    for source in range(len(neighbors)):
        row = [-1] * len(neighbors)
        row[source] = 0
        queue = deque([source])
        while queue:
            vertex = queue.popleft()
            for neighbor in neighbors[vertex]:
                if row[neighbor] == -1:
                    row[neighbor] = row[vertex] + 1
                    queue.append(neighbor)
        distances.append(row)
    pairs = list(combinations(range(len(neighbors)), 2))
    full_mask = (1 << len(pairs)) - 1
    masks = [sum(1 << index for index, (left, right) in enumerate(pairs) if row[left] != row[right]) for row in distances]
    for size in range(1, 4):
        for landmarks in combinations(range(len(neighbors)), size):
            covered = 0
            for landmark in landmarks:
                covered |= masks[landmark]
            if covered == full_mask:
                return size, list(landmarks)
    raise AssertionError('No resolving triple')


def arithmetic_roots(lengths, sign):
    roots = []
    for denominator in range(2, max(lengths) + 1):
        singular = [index for index, length in enumerate(lengths) if length % denominator == 0]
        if len(singular) < 2:
            continue
        for numerator in range(1, denominator):
            if gcd(numerator, denominator) != 1:
                continue
            signs = [(-1) ** (numerator * lengths[index] // denominator) for index in singular]
            if len(set(signs)) != 1:
                continue
            if len(singular) == 3:
                roots.append({'angle': [numerator, denominator], 'case': 'three_singular'})
                continue
            remaining = next(index for index in range(3) if index not in singular)
            shifted = lengths[remaining] - 1
            if shifted % denominator == 0 and (-1) ** (numerator * shifted // denominator) == sign * signs[0]:
                roots.append({'angle': [numerator, denominator], 'case': 'two_singular', 'singular_paths': singular})
    return sorted(roots, key=lambda row: Fraction(*row['angle']))


@lru_cache(maxsize=None)
def real_minpoly(numerator, denominator):
    return sp.Poly(sp.minimal_polynomial(2 * sp.cos(sp.pi * sp.Rational(numerator, denominator)), variable), variable).monic()


def predicted_factor(roots):
    factors = {}
    for row in roots:
        factor = real_minpoly(*row['angle'])
        factors[str(factor.as_expr())] = factor
    result = sp.Poly(1, variable)
    for factor in factors.values():
        result *= factor
    assert result.degree() == len(roots)
    return result.monic()


def mixed_distinct_roots(lengths, sign):
    common = gcd(gcd(lengths[0], lengths[1]), lengths[2])
    assert common % 2 == 1
    angles = [Fraction(2 * index, common) for index in range(1, (common - 1) // 2 + 1)]
    for left, right in combinations(range(3), 2):
        remaining = next(index for index in range(3) if index not in (left, right))
        first, second, shifted = lengths[left], lengths[right], lengths[remaining] - 1
        divisor = gcd(gcd(first, second), shifted)
        first //= divisor
        second //= divisor
        shifted //= divisor
        for index in range(1, divisor):
            if index * (first - second) % 2 == 0 and (-1) ** (index * (shifted - first)) == sign:
                angles.append(Fraction(index, divisor))
    assert len(angles) == len(set(angles))
    return sorted(angles)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--maximum', type=int, default=12)
    parser.add_argument('--output', type=Path, required=True)
    arguments = parser.parse_args()
    if not 2 <= arguments.maximum <= 20:
        parser.error('maximum must be between 2 and 20')
    rows = []
    totals = Counter()
    focused = Counter()
    for lengths in combinations_with_replacement(range(1, arguments.maximum + 1), 3):
        if lengths[1] < 2:
            continue
        neighbors = adjacency(lengths)
        dimension, landmarks = metric_dimension(neighbors)
        expected_dimension = 3 if lengths[0] == lengths[1] and lengths[2] in (lengths[0], lengths[0] + 2) else 2
        assert dimension == expected_dimension, (lengths, dimension)
        row = {'lengths': list(lengths), 'order': len(neighbors), 'metric_dimension': dimension, 'resolving_set': landmarks}
        focus = lengths[0] >= 2 and len(set(lengths)) == 3 and len({length % 2 for length in lengths}) == 2
        for name, sign in [('L', 1), ('Q', -1)]:
            characteristic, product = transfer_polynomial(lengths, sign)
            assert characteristic == direct_polynomial(neighbors, sign), (lengths, name, 'direct determinant')
            squarefree = sp.sqf_list(characteristic)[1]
            maximum = max(exponent for factor, exponent in squarefree)
            assert maximum <= 2
            repeated = sp.gcd(characteristic, characteristic.diff()).monic()
            singular = sp.gcd(repeated, product).monic()
            regular = repeated.exquo(singular).monic()
            roots = arithmetic_roots(lengths, sign)
            predicted = predicted_factor(roots)
            assert predicted == singular, (lengths, name, predicted, singular)
            row[name] = {'maximum_multiplicity': maximum, 'repeated_factor': str(repeated.as_expr()), 'singular_factor': str(singular.as_expr()), 'nonsingular_factor': str(regular.as_expr()), 'singular_roots': roots}
            totals['direct_determinants'] += 1
            totals['arithmetic_singular_factor_agreements'] += 1
            if focus:
                assert regular.degree() == 0, (lengths, name, 'nonsingular collision')
                assert mixed_distinct_roots(lengths, sign) == sorted(Fraction(*item['angle']) for item in roots)
                focused[name + '_singular_roots'] += singular.degree()
                focused[name + '_nonsingular_roots'] += regular.degree()
                focused[name + '_with_repetition'] += int(maximum == 2)
        label = 'both' if row['L']['maximum_multiplicity'] == dimension and row['Q']['maximum_multiplicity'] == dimension else 'L_only' if row['L']['maximum_multiplicity'] == dimension else 'Q_only' if row['Q']['maximum_multiplicity'] == dimension else 'neither'
        totals[label] += 1
        if lengths[0] >= 2:
            totals['lengths_at_least_two'] += 1
            totals['lengths_at_least_two_' + label] += 1
        if focus:
            focused['triples'] += 1
            focused[label] += 1
        rows.append(row)
    output = {'schema_version': 1, 'scope': 'All simple theta edge triples 1 <= a <= b <= c <= ' + str(arguments.maximum) + ', b >= 2', 'method': 'Exact integer characteristic polynomials, rational gcds, minimal polynomials of 2*cos(pi*k/d), and exhaustive graph distances', 'sympy_version': sp.__version__, 'total_triples': len(rows), 'totals': dict(totals), 'mixed_parity_distinct_lengths_at_least_two': dict(focused), 'rows': rows}
    arguments.output.write_text(json.dumps(output, indent=2, sort_keys=True) + '\n')
    print(json.dumps({key: value for key, value in output.items() if key != 'rows'}, indent=2, sort_keys=True))
    print('sha256=' + hashlib.sha256(arguments.output.read_bytes()).hexdigest())


if __name__ == '__main__':
    main()
