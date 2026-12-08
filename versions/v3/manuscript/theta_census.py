import argparse
import json
from collections import Counter, deque
from itertools import combinations
from pathlib import Path

import sympy as sp


variable = sp.Symbol('t')


def theta_graph(lengths):
    adjacency = [set(), set()]
    paths = []
    for length in lengths:
        interior = list(range(len(adjacency), len(adjacency) + length - 1))
        adjacency.extend(set() for vertex in interior)
        path = [0] + interior + [1]
        paths.append(path)
        for left, right in zip(path, path[1:]):
            adjacency[left].add(right)
            adjacency[right].add(left)
    return adjacency, paths


def distance_rows(adjacency):
    rows = []
    for source in range(len(adjacency)):
        distances = [-1] * len(adjacency)
        distances[source] = 0
        queue = deque([source])
        while queue:
            vertex = queue.popleft()
            for neighbor in adjacency[vertex]:
                if distances[neighbor] == -1:
                    distances[neighbor] = distances[vertex] + 1
                    queue.append(neighbor)
        assert min(distances) >= 0
        rows.append(distances)
    return rows


def metric_dimension(adjacency):
    rows = distance_rows(adjacency)
    pairs = list(combinations(range(len(adjacency)), 2))
    full = (1 << len(pairs)) - 1
    masks = [sum(1 << index for index, (left, right) in enumerate(pairs) if row[left] != row[right]) for row in rows]
    assert not any(mask == full for mask in masks)
    for size in (2, 3):
        for landmarks in combinations(range(len(adjacency)), size):
            covered = 0
            for landmark in landmarks:
                covered |= masks[landmark]
            if covered == full:
                return size, landmarks
    raise AssertionError('No resolving triple found')


def continuants(maximum):
    result = [sp.Poly(1, variable), sp.Poly(variable, variable)]
    for index in range(2, maximum + 1):
        result.append(sp.Poly(variable, variable) * result[-1] - result[-2])
    return result


continuant = continuants(60)


def transfer_polynomial(lengths, sign):
    denominator = [continuant[length - 1] for length in lengths]
    previous = [continuant[length - 2] if length >= 2 else sp.Poly(0, variable) for length in lengths]
    product = denominator[0] * denominator[1] * denominator[2]
    diagonal = sp.Poly(variable + sign, variable) * product
    off_diagonal = sp.Poly(0, variable)
    for index in range(3):
        other = denominator[(index + 1) % 3] * denominator[(index + 2) % 3]
        diagonal -= previous[index] * other
        off_diagonal += other
    return (diagonal * diagonal - off_diagonal * off_diagonal).exquo(product)


def maximum_multiplicity(polynomial):
    return max(exponent for factor, exponent in sp.sqf_list(polynomial)[1])


def graph_matrix(adjacency, sign):
    matrix = sp.zeros(len(adjacency))
    for vertex, neighbors in enumerate(adjacency):
        matrix[vertex, vertex] = len(neighbors)
        for neighbor in neighbors:
            matrix[vertex, neighbor] = -sign
    return matrix


def finite_case(lengths, direct_check):
    adjacency, paths = theta_graph(lengths)
    dimension, resolving_set = metric_dimension(adjacency)
    spectra = {}
    for name, sign in (('L', 1), ('Q', -1)):
        polynomial = transfer_polynomial(lengths, sign)
        assert polynomial.degree() == len(adjacency)
        if direct_check:
            matrix = sign * (2 * sp.eye(len(adjacency)) - graph_matrix(adjacency, sign))
            assert matrix.charpoly(variable).as_poly() == polynomial
        spectra[name] = maximum_multiplicity(polynomial)
    return {'lengths': lengths, 'order': len(adjacency), 'metric_dimension': dimension,
            'resolving_set': resolving_set, 'mm_L': spectra['L'], 'mm_Q': spectra['Q'],
            'L_equality': spectra['L'] == dimension, 'Q_equality': spectra['Q'] == dimension}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--maximum', type=int, default=12)
    parser.add_argument('--direct-check', action='store_true')
    parser.add_argument('--output', type=Path, required=True)
    arguments = parser.parse_args()
    if not 2 <= arguments.maximum <= 30:
        parser.error('--maximum must be between 2 and 30')
    cases = []
    for shortest in range(1, arguments.maximum + 1):
        for middle in range(max(2, shortest), arguments.maximum + 1):
            for longest in range(middle, arguments.maximum + 1):
                cases.append(finite_case((shortest, middle, longest), arguments.direct_check))
        print('Completed shortest length', shortest, flush=True)
    equal_checks = []
    for length in range(2, 31):
        for sign in (1, -1):
            polynomial = transfer_polynomial((length, length, length), sign)
            quotient = polynomial.exquo(continuant[length - 1] ** 2)
            assert sp.gcd(quotient, continuant[length - 1]).degree() == 0
            assert maximum_multiplicity(polynomial) == 2
        equal_checks.append(length)
    adjacent_checks = []
    for length in range(2, 31):
        shorter = continuant[length - 1]
        longer = continuant[length]
        repeated = longer + 2 * shorter
        laplacian = transfer_polynomial((length, length + 1, length + 1), 1)
        signless = transfer_polynomial((length, length + 1, length + 1), -1)
        assert laplacian == sp.Poly(variable - 2, variable) * longer * repeated ** 2
        assert sp.gcd(repeated, repeated.diff()).degree() == 0
        assert sp.gcd(laplacian, laplacian.diff()).monic() == repeated.monic()
        assert maximum_multiplicity(laplacian) == 2
        assert maximum_multiplicity(signless) == (2 if length % 2 else 1)
        expected_gcd = sp.Poly(variable if length % 2 else 1, variable).monic()
        assert sp.gcd(signless, signless.diff()).monic() == expected_gcd
        if arguments.direct_check:
            adjacency, paths = theta_graph((length, length + 1, length + 1))
            for sign, polynomial in ((1, laplacian), (-1, signless)):
                matrix = sign * (2 * sp.eye(len(adjacency)) - graph_matrix(adjacency, sign))
                assert matrix.charpoly(variable).as_poly() == polynomial
        adjacent_checks.append({'n': length, 'mm_L': 2, 'mm_Q': 2 if length % 2 else 1,
                                'distinct_repeated_L_roots': repeated.degree(),
                                'repeated_Q_eigenvalues': [2] if length % 2 else []})
    counts = Counter(('both' if row['L_equality'] and row['Q_equality'] else 'L_only' if row['L_equality'] else 'Q_only' if row['Q_equality'] else 'neither') for row in cases)
    result = {'schema_version': 1, 'sympy_version': sp.__version__,
              'scope': f'All simple theta edge triples 1 <= a <= b <= c <= {arguments.maximum}, b >= 2',
              'arithmetic': 'Exact graph distances and rational polynomial square-free decomposition',
              'independent_direct_determinants': arguments.direct_check,
              'counts': dict(counts), 'equal_length_spectral_checks': equal_checks, 'cases': cases}
    result['adjacent_length_spectral_checks'] = adjacent_checks
    arguments.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'total': len(cases), 'counts': dict(counts)}), flush=True)


if __name__ == '__main__':
    main()
