#!/usr/bin/env python3
"""Two independent binary order-4096 examples.

The ambient field is represented directly. No skew polynomial implementation
or third-party mathematics package is used. Slot counts and symmetries use
the 12 x 12 x 12 tensor, without a nucleus or isotopy classifier.
"""
from collections import Counter
from itertools import product

N = 4095
exp = []
g = 1
for _ in range(N):
    exp.append(g)
    g <<= 1
    if g & 4096:
        g ^= 0b1000001010011  # T^12 + T^6 + T^4 + T + 1
assert len(set(exp)) == N and g == 1
log = {x: i for i, x in enumerate(exp)}


def multiply(a, b):
    return exp[(log[a]+log[b]) % N] if a and b else 0


def power(a, n):
    return exp[log[a]*n % N] if a else 0


z, y = exp[1365], exp[273]
assert z ^ power(z, 2) == 1
assert power(y, 2) ^ y == z
K = [exp[585*j] for j in range(3)]
L = [exp[65*j] for j in range(6)]
V = range(12)
all_inputs = list(product(V, repeat=3))


def span(basis):
    out = [0]
    for x in basis:
        out += [y ^ x for y in out]
    return out


def rank(vectors):
    piv = {}
    for x in vectors:
        while x:
            j = x.bit_length()-1
            if j in piv:
                x ^= piv[j]
            else:
                piv[j] = x
                break
    return len(piv)


def spaces(number):
    gamma = exp[number]
    w = exp[65] if number == 1 else 1
    mult = multiply(w, power(gamma, 257))
    def top(c):
        t = c ^ power(c, 2) ^ power(c, 4)
        assert t in (0, 1)
        return multiply(mult, c ^ (z*t))
    return (K, [multiply(gamma,b) for b in L], [top(c) for c in K])


def exponents(number,transpose=False):
    rows = tuple(frozenset(log[a] for a in span(basis) if a)
                 for basis in spaces(number))
    assert tuple(map(len, rows)) == (7,63,7)
    if transpose:
        return (rows[0],frozenset(256*x % N for x in rows[2]),
                frozenset(16*x % N for x in rows[1]))
    return rows


def tensor_check(number):
    columns = []
    for j,basis in enumerate(spaces(number)):
        for c in basis:
            columns.append([multiply(c,power(1 << i, 256**j)) for i in V])
    matrices = [sum(v << (12*i) for i,v in enumerate(M)) for M in columns]
    assert rank(matrices) == 12
    hist = Counter(rank((M >> (12*i)) & 4095 for i in V) for M in span(matrices))
    assert hist == {0:1,12:4095}
    tensor = {(i,j,k):(columns[j][i]>>k)&1 for i,j,k in all_inputs}
    # Each mask is a column of 12 tensor entries obtained by varying one slot.
    def col(t,slot):
        return sum(tensor[t[:slot]+(i,)+t[slot+1:]] << i for i in V)
    masks = {t:tuple(col(t,h) for h in range(3)) for t in all_inputs}
    eq = {t:tuple(masks[t][u] << (12*t[u]) for u in range(3)) for t in all_inputs}
    pairs = [(0,1),(0,2),(1,2)]
    slot_dims = []
    sym_dims = []
    for a,b in pairs:
        slot_dims.append(288-rank(m[a] ^ (m[b]<<144) for m in eq.values()))
        def sym_rows():
            for t in all_inputs:
                u = list(t)
                u[a],u[b] = t[b],t[a]
                yield eq[t][a] ^ eq[tuple(u)][a]
        sym_dims.append(144-rank(sym_rows()))
    center = 432-rank((m[a] << (144*a)) ^ (m[b] << (144*b))
                      for m in eq.values() for a,b in pairs[:2])
    assert slot_dims == [1,4,1] and sym_dims == [0,0,0] and center == 1
    print(f"example {number}: ranks {sorted(hist.items())}, slot dimensions {slot_dims},"
          f" center dimension {center}, symmetry dimensions {sym_dims}")


def transport_count(source, target, transpose):
    # The input/output centralizer is H=F16. The intermediate field F4
    # acting on the spread singles out the 6-dimensional middle
    # subspace. Its two idealizers are L=F64. Hence P,R normalize the
    # multiplication field HL=F4096. P = lambda * Frob^i, PR = d * sigma^t,
    # sigma = Frob^8. Division by the H^* scalars on lambda is harmless.
    src = exponents(source)
    dst = exponents(target, transpose)
    count = 0
    for t in range(3):
        if any(len(src[j]) != len(dst[(j+t)%3]) for j in range(3)):
            continue
        for i in V:
            img = [tuple(x*(1<<i) % N for x in row) for row in src]
            for d in dst[t]:
                for r in range(273):
                    def inclusion(j):
                        a = (r+(d-r)*256**j) % N
                        return all((x+a) % N in dst[(j+t)%3] for x in img[j])
                    count += 15*all(inclusion(j) for j in (0,1,2))
    return count


if __name__ == "__main__":
    print(f"gamma = 2, y = {y}, z = {z}, w_1 = {exp[65]}, w_2 = 1")
    for i in (1,2):
        tensor_check(i)
    for transpose in (False,True):
        grid = [[transport_count(i,j,transpose) for j in (1,2)] for i in (1,2)]
        assert grid == ([[0,0],[0,0]] if transpose else [[315,0],[0,315]])
        print(f"transport counts with target transpose={transpose}: {grid}")
    print("All order-4096 checks passed.")
