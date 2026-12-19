"""Compare direct ternary counts with paths from the zero history (Python 3.10+)."""

from collections import Counter
from math import gcd, prod


MAX_LENGTH = 12


def allowed(value):
    """Test all ternary digits, including those beyond the input length."""
    while value:
        value, digit = divmod(value, 3)
        if digit == 2:
            return False
    return True


def direct_counts(multiplier):
    """Enumerate exactly the inputs below 3**n having only digits 0 and 1."""
    inputs = [0]
    for n in range(MAX_LENGTH + 1):
        modulus = 3**n
        prefixes = integers = 0
        for x in inputs:
            y = multiplier * x
            prefixes += allowed(y % modulus)
            integers += allowed(y)
        yield n, (prefixes, integers)
        if n < MAX_LENGTH:
            inputs += [x + modulus for x in inputs]


def graph_counts(a, b):
    """Count all paths of length m and returns of length m+b in one class."""
    zero = (0,) * b
    paths = Counter({zero: 1})
    totals, returns = [1], [1]
    for _ in range(MAX_LENGTH + b):
        following = Counter()
        for word, count in paths.items():
            for bit in (0, 1):
                if bit - word[b - a] + word[0] in (0, 1):
                    following[word[1:] + (bit,)] += count
        paths = following
        totals.append(sum(paths.values()))
        returns.append(paths[zero])
    # Ending at zero forces the final b appended digits to be zero.
    return totals, returns[b:]


def main():
    cases = inputs = 0
    for b in range(2, 10):
        for a in range(1, b):
            if gcd(a, b) != 1:
                continue
            totals, returns = graph_counts(a, b)
            for g in (1, 2, 3):
                multiplier = 1 - 3**(g*a) + 3**(g*b)
                for n, direct in direct_counts(multiplier):
                    lengths = [len(range(i, n, g)) for i in range(g)]
                    graph = (prod(totals[m] for m in lengths),
                             prod(returns[m] for m in lengths))
                    if direct != graph:
                        raise ValueError(f"{a=}, {b=}, {g=}, {n=}: {direct=} vs {graph=}")
                    cases += 1
                    inputs += 2**n
    print(f"Verified both prefix and integer counts for {cases} cases ({inputs} inputs).")


if __name__ == "__main__":
    main()
