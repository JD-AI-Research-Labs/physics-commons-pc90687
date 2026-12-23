"""Exact finite checks of (A2), the third sample and the coefficient signs.

Use the square below at beta = 2 log(2), with two minus neighbors outside at
each vertex. In the coefficient test the formal variable is beta*h/2.

    0 -- 1
    |    |
    2 -- 3
"""
from fractions import Fraction as Q
from itertools import product


def require(test):
    if not test:
        raise ArithmeticError("check failed")


sites = range(4)
edges = ((0, 1), (2, 3), (0, 2), (1, 3))
core = {0, 1}
samples = list(product((-1, 1), repeat=4))


def weight(s):
    return Q(2)**(sum(s[i]*s[j] for i, j in edges)-2*sum(s))


def allowed(s, t, e):
    i, j = e
    return s[i] != t[i] and s[j] != t[j] and s[i] == s[j]


def marked_weight(s, t, marks):
    eligible = {e for e in edges if allowed(s, t, e)}
    require(marks <= eligible)
    return weight(s)*weight(t)*Q(15**len(marks), 16**len(eligible))


def connected(marks, seed):
    while True:
        enlarged = seed | {v for e in marks if seed.intersection(e) for v in e}
        if enlarged == seed:
            return seed
        seed = enlarged


def exchange(s, t, chosen):
    return tuple(t[i] if i in chosen else s[i] for i in sites)


def check_graph():
    # The independent uniforms on the observed core are represented by a bit.
    total = observed = 0
    pair = {(i, j): Q(0) for i in sites for j in sites if i < j}
    for s, z in product(samples, repeat=2):
        eligible = [e for e in edges if allowed(s, z, e)]
        for bits in product((False, True), repeat=len(eligible)):
            marks = {e for e, bit in zip(eligible, bits) if bit}
            p = marked_weight(s, z, marks)
            total += p
            for i, j in pair:
                if j in connected(marks, {i}):
                    pair[i, j] += p
            seed = {i for i in core if s[i] != z[i]}
            chosen = connected(marks, seed)
            x, y = exchange(s, z, chosen), exchange(z, s, chosen)
            require(marked_weight(x, y, marks) == p)
            require(exchange(x, y, chosen) == s and exchange(y, x, chosen) == z)
            for t, bit in product(samples, (False, True)):
                require((bit and allowed(s, t, edges[0])) == (bit and allowed(y, t, edges[0])))
                observed += 1
    norm = sum(weight(s) for s in samples)
    require(total == norm**2)
    for (i, j), mass in pair.items():
        first = sum(weight(s)*s[i] for s in samples)
        second = sum(weight(s)*s[j] for s in samples)
        joint = sum(weight(s)*s[i]*s[j] for s in samples)
        require(2*mass == norm*joint-first*second)
    print("Pair covariances and third-sample comparisons:", len(pair), observed)


def check_derivatives():
    norm = sum(weight(s) for s in samples)
    magnet = sum(weight(s)*s[0] for s in samples)/norm
    # Differentiate the rational function of y=exp(beta*h/2) at y=1.
    z1 = sum(weight(s)*sum(s) for s in samples)/norm
    z2 = sum(weight(s)*sum(s)*(sum(s)-1) for s in samples)/norm
    w1 = sum(weight(s)*s[0]*sum(s) for s in samples)/norm
    w2 = sum(weight(s)*s[0]*sum(s)*(sum(s)-1) for s in samples)/norm
    first = w1-magnet*z1
    second = first+w2-magnet*z2-2*first*z1
    cumulant2 = sum(weight(s)*(s[0]-magnet)*(sum(s)-z1) for s in samples)/norm
    cumulant3 = sum(weight(s)*(s[0]-magnet)*(sum(s)-z1)**2 for s in samples)/norm
    require(first == cumulant2 > 0 and second == cumulant3 > 0)
    print("First and second derivatives in beta*h/2:", first, second)


if __name__ == "__main__":
    check_graph()
    check_derivatives()
