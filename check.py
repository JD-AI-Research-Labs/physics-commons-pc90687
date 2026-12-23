"""Finite checks for the replica exchange and critical constants in proof.md.

Take beta = 2 log 2, field h = 1 for the first sample, zero for the second.
On the patch below, each single-copy interaction factor is 2 or 1/2.
Conditional on eligibility the mark probability is 15/16.
"""
from fractions import Fraction as Q
from itertools import product


def require(condition):
    if not condition:
        raise ArithmeticError("identity failed")


# Open 2 by 3 patch. Only edges of the left square receive marks.
#     0 --- 1 --- 2
#     |     |     |
#     3 --- 4 --- 5
edges = ((0, 1), (0, 3), (3, 4), (1, 4), (1, 2), (4, 5), (2, 5))
inner = edges[:4]
core = {0, 3}


def eligible(s, t):
    return tuple((i, j) for i, j in inner
                 if s[i] != t[i] and s[j] != t[j] and s[i] == s[j])


def weight(s, t, marks):
    possible = eligible(s, t)
    require(marks.issubset(possible))
    exponent = sum(s) + sum(s[i]*s[j] + t[i]*t[j] for i, j in edges)
    return Q(2)**exponent * Q(15**len(marks), 16**len(possible))


def swap(s, t, marks):
    chosen = {i for i in core if s[i] != t[i]}
    while True:
        spread = chosen | {v for e in marks if chosen.intersection(e) for v in e}
        if spread == chosen:
            break
        chosen = spread
    first = tuple(t[i] if i in chosen else v for i, v in enumerate(s))
    second = tuple(s[i] if i in chosen else v for i, v in enumerate(t))
    return first, second, chosen


def check_exchange():
    pairs = count = 0
    samples = tuple(product((-1, 1), repeat=6))
    for s, t in product(samples, repeat=2):
        pairs += 1
        possible = eligible(s, t)
        total = Q(0)
        for bits in product((False, True), repeat=len(possible)):
            marks = {e for e, bit in zip(possible, bits) if bit}
            p = weight(s, t, marks)
            total += p
            x, y, chosen = swap(s, t, marks)
            require(swap(x, y, marks) == (s, t, chosen))
            require(all(x[i] == t[i] for i in core))
            transferred = sum(y)-sum(t)
            require(sum(s)-sum(x) == transferred)
            crossing = sum(s[i]*s[j] + t[i]*t[j] - x[i]*x[j] - y[i]*y[j]
                           for i, j in ((1, 2), (4, 5)))
            require(abs(crossing) <= 4*len(chosen.intersection({1, 4})))
            require(p == weight(x, y, marks) * Q(2)**(transferred+crossing))
            count += 1
        unmarked = Q(2)**sum(s)
        for spins in (s, t):
            for i, j in edges:
                unmarked *= 2 if spins[i] == spins[j] else Q(1, 2)
        require(total == unmarked)
    print("Spin pairs and marked cases:", pairs, count)


def check_constants():
    for d, F, a in product(range(3, 11), (Q(1, 7), Q(11, 3)), (Q(1), Q(5, 6))):
        # a = beta*m
        b = (d-1)*F/(d*a)
        V = b**d
        E = F*b**(d-1) - a*V
        require(E == (F/b - a)*V == (F/d)**d*((d-1)/a)**(d-1))
        require(F/b-a == a/(d-1))
        if d == 3:
            require(E/4 == F**3/(27*a**2))
    print("Critical volume and barrier identities passed, dimensions 3 to 10")


if __name__ == "__main__":
    check_exchange()
    check_constants()
