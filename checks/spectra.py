"""Finite exact cross-checks for component radii and the Hermite bound, Python 3.10+ and stdlib only."""
from fractions import Fraction as F
from math import comb, gcd
from collections import Counter


def digit(word, j):
    return word >> j & 1


def labels(word, a, b):
    return sum((digit(word, j) ^ digit(word, (j+a) % b) ^ (j+a >= b)) << j
               for j in range(b))


def transitions(word, a, b):
    return tuple(word >> 1 | (v << (b-1)) for v in range(2)
                 if 0 <= v - digit(word, b-a) + digit(word, 0) <= 1)


def rotate(mark, b):
    return mark >> 1 | (mark & 1) << (b-1)


def mark_edges(mark, a, b):
    yield rotate(mark, b)
    if digit(mark, b-a):
        yield rotate(mark ^ 1 ^ (1 << (b-a)), b)


def reachable(edges, start):
    todo, seen = [start], {start}
    while todo:
        for v in edges[todo.pop()]:
            if v not in seen:
                seen.add(v)
                todo.append(v)
    return seen


def components(edges):
    """Kosaraju, iterative and independent of the particle rules."""
    rev = [[] for _ in edges]
    for u, adj in enumerate(edges):
        for v in adj:
            rev[v].append(u)
    visited, order = set(), []
    for u in range(len(edges)):
        stack = [u]
        while stack:
            v = stack.pop()
            if v < 0:
                order.append(~v)
            elif v not in visited:
                visited.add(v)
                stack.append(~v)
                stack.extend(edges[v])
    visited.clear()
    for u in reversed(order):
        if u in visited:
            continue
        block, stack = set(), [u]
        while stack:
            v = stack.pop()
            if v not in visited:
                visited.add(v)
                block.add(v)
                stack.extend(rev[v])
        yield block


def wedge_trace(a, b, k, n):
    """Trace of wedge^k(T^n) via Newton sums. Here a and k are odd."""
    powers, elementary = [b], [1]
    for j in range(1, k*n+1):
        # z^b - z^(b-a) - 1
        u = a if j == a else powers[j-a] if j > a else 0
        v = powers[j-b] if j >= b else 0
        powers.append(u+v)
    for j in range(1, k+1):
        s = sum((-1)**(i-1)*elementary[j-i]*powers[n*i] for i in range(1, j+1))
        assert s % j == 0
        elementary.append(s//j)
    return elementary[k]


def check_pair(a, b):
    words = range(2**b)
    graph = [transitions(x, a, b) for x in words]
    label = [labels(x, a, b) for x in words]
    ks = list(range(a % 2, b+1, 2))
    sector = {k: set() for k in ks}
    quotient = {}
    for x, v in enumerate(label):
        sector[v.bit_count()].add(x)
        assert v == label[x ^ (2**b-1)]
        assert int(format(v, f'0{b}b')[::-1], 2) ^ (2**b-1) == labels(int(format(x, f'0{b}b')[::-1], 2), b-a, b)
        actual = tuple(sorted(label[y] for y in graph[x]))
        assert actual == tuple(sorted(mark_edges(v, a, b)))
        quotient[v] = actual
    assert {frozenset(s) for s in components(graph)} == {frozenset(s) for s in sector.values()}
    assert all(len(s) == 2*comb(b,k) for k,s in sector.items())
    assert reachable(graph, 0) == set.union(*(sector[k] for k in ks if k <= a))
    if b > 9:
        return 0
    count = 0
    for k in ks:
        traces = [0]*13
        for start in {label[x] for x in sector[k]}:
            frontier = {start: 1}
            for n in range(1,13):
                new = Counter()
                for v, weight in frontier.items():
                    for u in quotient[v]:
                        if u.bit_count() == k:
                            new[u] += weight
                traces[n] += new[start]
                frontier = new
        for n in range(1,13):
            aa, kk = (a,k) if a % 2 else (b-a,b-k)
            assert traces[n] == wedge_trace(aa,b,kk,n)
            count += 1
    return count


def hermite_expectation(moments):
    """Compute E[Q] as constant plus a multiple of log(2)."""
    matrix = [[s**i for i in range(6)] + [F(0), F(j)] for s,j in ((1,0),(4,2),(8,3))]
    matrix += [[0]+[i*s**(i-1) for i in range(1,6)] + [F(1,s), F(0)] for s in (1,4,8)]
    matrix = [list(map(F,row)) for row in matrix]
    for i in range(6):
        pivot = matrix[i][i]
        matrix[i] = [v / pivot for v in matrix[i]]
        for j in range(6):
            if i != j:
                matrix[j] = [u - matrix[j][i]*v for u,v in zip(matrix[j], matrix[i])]
    return tuple(sum(moments[i]*matrix[i][j] for i in range(6)) for j in (6,7))


def check_hermite():
    generic = [sum(comb(j,l)**2*comb(2*l,l) for l in range(j+1)) for j in range(6)]
    table = {
        (631,4463): (F(-905,9408), F(59431,49392)),
        (639,4663): (F(-143,3136), F(18457,16464)),
        (639,4673): (F(-1,252), F(5651,5292)),
        (639,4653): (F(-1231,14112), F(86999,74088)),
    }
    seen = set()
    for b in range(4,13):
        for a in range(1,b,2):
            if gcd(a,b) != 1:
                continue
            poly, moments = {0:1}, []
            for j in range(6):
                moments.append(sum(u*u for u in poly.values()))
                nex = Counter()
                for i,u in poly.items():
                    nex[i+b] += u
                    nex[i+b-a] -= u
                    nex[i] -= u
                poly = nex
            assert moments[:4] == [1,3,15,93]
            assert b < 6 or generic == moments
            pair = tuple(moments[-2:])
            A, B = hermite_expectation(moments)
            assert table[pair] == (A,B)
            seen.add(pair)
            assert B > 0 and A+F(347,500)*B < F(37,50)
    assert seen == set(table)
    y = F(1,3)
    assert 2*(y+y**3/3+y**5/5+y**7/(7*(1-y*y))) < F(347,500)
    y = F(9,49)
    assert 2*(y+y**3/3) > F(37,100)
    return len(table)


if __name__ == "__main__":
    pairs = [(a,b) for b in range(2,13) for a in range(1,b) if gcd(a,b) == 1]
    ntr = sum(check_pair(a,b) for a,b in pairs)
    print("Coprime pairs, 2 <= b <= 12:", len(pairs))
    print("States checked:", sum(2**b for a,b in pairs))
    print("Exact exterior-power traces, b <= 9 and 1 <= n <= 12:", ntr)
    print("Exact Hermite rows:", check_hermite())
