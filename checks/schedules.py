"""Exhaustive small tests of periodic departures and finite midpoint rounding."""

from collections import Counter
from itertools import combinations, product


def closed_walks(N, r, period):
    """Count closed occupation paths by their departure times from site 0."""
    graph = {}
    for sites in combinations(range(N), r):
        rotation = tuple(sorted((i + 1) % N for i in sites))
        graph[sites] = [(rotation, 0 in sites)]
        if 0 in sites and N - 1 not in sites:
            waiting = (0,) + tuple(i + 1 for i in sites if i != 0)
            graph[sites].append((waiting, False))

    counts = Counter()

    def visit(start, state, t, times):
        if t == period:
            if state == start:
                counts[times] += 1
            return
        for target, departs in graph[state]:
            visit(start, target, t + 1, times + (t,) if departs else times)

    for start in graph:
        visit(start, start, 0, ())
    return counts


def periodic_schedules(N, r, period):
    """Test every nonempty subset of the time slots, keeping the time origin."""
    for size in range(1, period + 1):
        for times in combinations(range(period), size):
            # The r-th subsequent departure can be several periods away.
            def a(i):
                return times[i % size] + period * (i // size)

            if all(a(i + r - 1) < times[i] + N <= a(i + r) for i in range(size)):
                yield times


def finite_schedules(N, r, q):
    """Build D_{q,N} by testing the new inequalities at each added endpoint."""
    words = {(0,)}
    for _ in range(q):
        words = {
            a + (t,)
            for a in words
            for t in range(a[-1] + 1, a[-1] + N)
            if len(a) < r or t >= a[-r] + N
            if len(a) < r - 1 or t <= a[1-r] + N - 1
        }
    return words


def check_midpoints(N, r, q):
    left, middle, right = (finite_schedules(n, r, q) for n in (N-1, N, N+1))
    for x, y in product(left, right):
        sums = tuple(a + b for a, b in zip(x, y))
        lower = tuple(t // 2 for t in sums)
        upper = tuple((t + 1) // 2 for t in sums)
        if lower not in middle or upper not in middle or lower[-1] + upper[-1] != sums[-1]:
            raise ValueError(f"Midpoint failure at {N=}, {r=}, {q=}, {x=}, {y=}")
    return len(left) * len(right)


def main():
    cases = walks = 0
    for N in range(3, 9):
        for r in range(3, N + 1, 2):
            for period in range(1, 11):
                actual = closed_walks(N, r, period)
                expected = Counter(periodic_schedules(N, r, period))
                if actual != expected:
                    raise ValueError(f"Schedule mismatch at {N=}, {r=}, {period=}")
                if N == r and actual != Counter({tuple(range(period)): 1}):
                    raise ValueError(f"Full occupancy failure at {N=}, {period=}")
                cases += 1
                walks += sum(actual.values())
    print(f"Periodic cases: {cases}. Closed paths with unique schedules: {walks}.")
    pairs = sum(check_midpoints(N, r, q) for r in (3, 5)
                for N in range(r + 1, 8) for q in range(1, 7))
    print(f"Finite schedule pairs with both rounded midpoints verified: {pairs}.")


if __name__ == "__main__":
    main()
