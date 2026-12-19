"""Verify the peak gaps at depths 1 through 9 with integer arithmetic.

Run with Python 3.10 or later. Each entry [x, y] under key k in centres.json
proposes a disk of centre (x + i*y)/D and radius R/D for
p_k(t) = t**(k+1) - t**k - 1. The proposals were generated once by rounding
the scaled real and imaginary parts of numpy.roots([1, -1] + [0]*(k-1) + [-1]).
Only the standard library is needed to verify them.
"""

import json
from itertools import combinations
from math import isqrt, prod
from pathlib import Path

D = 10**14
R = 10**4  # R/D = 10**(-10)
DEPTHS = range(1, 10)
Gaussian = tuple[int, int]


def multiply(z: Gaussian, w: Gaussian) -> Gaussian:
    x, y = z
    u, v = w
    return x*u - y*v, x*v + y*u


def floor_modulus(z: Gaussian) -> int:
    x, y = z
    return isqrt(x*x + y*y)


def certify_disk(k: int, z: Gaussian) -> tuple[int, int]:
    """Return strict bounds for D times the modulus of the enclosed root."""
    x, y = z
    power = (1, 0)
    for _ in range(k - 1):
        power = multiply(power, z)

    # For c = z/D the following pairs represent D**(k+1) p_k(c)
    # and D**k p'_k(c), respectively.
    a, b = multiply(multiply(power, z), (x - D, y))
    value = (a - D**(k + 1), b)
    derivative = multiply(power, ((k + 1)*x - k*D, (k + 1)*y))

    # On the disk, |p''_k|/2 <= (k+1)**2 max(1, |c| + R/D)**(k-1).
    # Scale the entire Rouche inequality by D**(k+1).
    m = floor_modulus(z)
    remainder = (k + 1)**2 * max(D, m + 1 + R)**(k - 1) * R**2
    if floor_modulus(value) + 1 + remainder >= R * floor_modulus(derivative):
        raise ValueError(f"Rouche inequality failed for k={k}, z={z}")
    if m <= R:
        raise ValueError(f"Nonpositive modulus bound for k={k}, z={z}")
    return m - R, m + 1 + R


def product_bounds(k: int, count: int, entries: list) -> tuple[int, int]:
    """Bound the product of the largest count moduli in units of D**(-count)."""
    if not isinstance(entries, list) or len(entries) != k + 1:
        raise ValueError(f"Expected {k + 1} centres for k={k}")
    centres = []
    for pair in entries:
        if not (isinstance(pair, list) and len(pair) == 2
                and all(type(t) is int for t in pair)):
            raise ValueError(f"Invalid grid coordinates for k={k}")
        centres.append(tuple(pair))
    for (x, y), (u, v) in combinations(centres, 2):
        if (x - u)**2 + (y - v)**2 <= (2*R)**2:
            raise ValueError(f"Disks are not disjoint for k={k}")

    # The k+1 disjoint disks account for all roots, with multiplicity.
    # Order statistics are monotone in every coordinate, even with ties.
    lower, upper = zip(*(certify_disk(k, z) for z in centres))
    return (prod(sorted(lower, reverse=True)[:count]),
            prod(sorted(upper, reverse=True)[:count]))


def gap_bounds(j: int, data: dict) -> tuple[int, int]:
    """Outward integer bounds for 10**9 times the middle minus its best neighbour."""
    count = 2*j + 1
    left, middle, right = (
        product_bounds(k, count, data[str(k)]) for k in range(6*j, 6*j + 3)
    )
    lower = middle[0] - max(left[1], right[1])
    upper = middle[1] - max(left[0], right[0])
    denominator = D**count
    return (10**9 * lower // denominator, -(-10**9 * upper // denominator))


def main() -> None:
    data = json.loads(Path(__file__).with_name("centres.json").read_text("ascii"))
    expected = {str(6*j + i) for j in DEPTHS for i in range(3)}
    if not isinstance(data, dict) or data.keys() != expected:
        raise ValueError("Unexpected set of polynomial indices")

    for j in DEPTHS:
        lower, upper = gap_bounds(j, data)
        if not 0 < lower < upper:
            raise ValueError(f"Positive gap not certified at j={j}")
        if j == 9 and (lower < 66836 or upper > 66847):
            raise ValueError("The stated enclosure at depth 9 was not certified")
        print(f"{lower} < 10^9 Delta_{j} < {upper}")
    print(f"Verified {sum(map(len, data.values()))} disks for {len(data)} polynomials.")


if __name__ == "__main__":
    main()
