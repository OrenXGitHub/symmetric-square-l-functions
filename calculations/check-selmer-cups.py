"""Certify the five McCallum--Sharifi cup-product rows by exact arithmetic."""

from fractions import Fraction
from math import comb


ROWS = [
    (37, 32, 1, 26, (), ()),
    (59, 44, 6, 45, (), ()),
    (101, 68, 15, 56, (13,), ()),
    (157, 62, 29, 85, (31,), (49,)),
    (157, 110, 22, 7, (), ()),
]


def bernoulli_numbers(max_weight):
    values = [Fraction(1)]
    for n in range(1, max_weight + 1):
        total = sum(comb(n + 1, j) * values[j] for j in range(n))
        values.append(-total / (n + 1))
    return values


def normalized_kernel(matrix, p, coordinate):
    rows = [row.copy() for row in matrix]
    width = len(rows[0])
    pivots = []
    for col in range(width):
        rank = len(pivots)
        pivot = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[pivot], rows[rank] = rows[rank], rows[pivot]
        inverse = pow(rows[rank][col], -1, p)
        rows[rank] = [inverse * entry % p for entry in rows[rank]]
        for i, row in enumerate(rows):
            if i != rank and row[col]:
                scale = row[col]
                rows[i] = [(a - scale * b) % p for a, b in zip(row, rows[rank])]
        pivots.append(col)
    free_columns = [i for i in range(width) if i not in pivots]
    assert len(free_columns) == 1
    free = free_columns[0]
    vector = [0] * width
    vector[free] = 1
    for row, col in enumerate(pivots):
        vector[col] = -rows[row][free] % p
    assert vector[coordinate]
    scale = pow(vector[coordinate], -1, p)
    vector = [a * scale % p for a in vector]
    assert all(sum(a * b for a, b in zip(row, vector)) % p == 0 for row in matrix)
    return vector, len(pivots)


def check_row(p, k, count, first, expected_cup_zeros, expected_bernoulli_zeros, bernoulli):
    columns = [
        (a, (k - a) % (p - 1))
        for a in range(1, p - 1, 2)
        if a < (k - a) % (p - 1)
    ]

    def coefficient(b, a):
        exponent = (1 - k + a) % (p - 1)
        return (
            (1 + pow(b, 1 - a, p) - pow(2, 1 - a, p))
            * (1 - pow(2, exponent, p))
            * (1 - pow(b - 1, exponent, p))
        )

    matrix = [
        [(coefficient(b, a) - coefficient(b, j)) % p for a, j in columns]
        for b in range(4, p, 2)
    ]
    vector, rank = normalized_kernel(matrix, p, columns.index((1, k - 1)))
    pairings = dict(zip(columns, vector))
    pairings.update({(j, a): -v % p for (a, j), v in zip(columns, vector)})
    twists = list(range(3, min(k - 3, p - k - 1) + 1, 2))
    cup_values = {t: pairings.get((t, k - t), 0) for t in twists}
    cup_zeros = tuple(t for t, value in cup_values.items() if not value)
    bernoulli_zeros = tuple(
        t for t in twists
        if (bernoulli[k - 1 + t] / (k - 1 + t)).numerator % p == 0
    )
    assert len(twists) == count
    assert cup_values[3] == first
    assert cup_zeros == expected_cup_zeros
    assert bernoulli_zeros == expected_bernoulli_zeros
    assert (bernoulli[k] / k).numerator % p == 0
    assert (bernoulli[k] / k).numerator % p**2 != 0
    print((p, k), "columns", len(columns), "rank", rank, "twists", count,
          "q(3)", first, "cup zeros", cup_zeros, "Bernoulli zeros", bernoulli_zeros)
    return count - len(set(cup_zeros) | set(bernoulli_zeros))


def main():
    bernoulli = bernoulli_numbers(max(p for p, *_ in ROWS) - 3)
    acyclic = sum(check_row(*row, bernoulli) for row in ROWS)
    assert acyclic == 70
    print("Acyclic cases:", acyclic)


if __name__ == "__main__":
    main()
