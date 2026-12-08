import json
from itertools import combinations
from pathlib import Path

import sympy as sp

from check_singular import arithmetic_roots, mixed_distinct_roots, predicted_factor, transfer_polynomial


def main():
    count = 0
    for lengths in combinations(range(2, 21), 3):
        if len({length % 2 for length in lengths}) != 2:
            continue
        for sign in (1, -1):
            characteristic, product = transfer_polynomial(lengths, sign)
            repeated = sp.gcd(characteristic, characteristic.diff()).monic()
            singular = sp.gcd(repeated, product).monic()
            assert repeated == singular, (lengths, sign, 'nonsingular factor')
            roots = arithmetic_roots(lengths, sign)
            assert predicted_factor(roots) == repeated, (lengths, sign)
            assert len(mixed_distinct_roots(lengths, sign)) == repeated.degree()
            assert max(exponent for factor, exponent in sp.sqf_list(characteristic)[1]) <= 2
            count += 1
    summary = {'maximum_edge_length': 20, 'mixed_parity_distinct_triples': count // 2, 'matrix_cases': count, 'arithmetic_factor_agreements': count, 'nonsingular_repeated_factors': 0, 'method': 'Exact recurrence characteristic polynomials and rational gcds; minimal-polynomial comparison of every selected angle'}
    (Path(__file__).resolve().parent / 'extended-check.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary))


if __name__ == '__main__':
    main()
