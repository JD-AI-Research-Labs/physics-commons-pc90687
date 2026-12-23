"""Exact finite checks of the marked path encoding and directed interface in upper.md."""
from itertools import combinations, product


def require(test):
    if not test:
        raise ArithmeticError("check failed")


sites = tuple(product(range(3), range(2)))
edges = tuple((u, v) for u, v in combinations(sites, 2)
              if sum(abs(i-j) for i, j in zip(u, v)) == 1)


def components(disagree, marks):
    left = set(disagree)
    while left:
        piece = {left.pop()}
        while True:
            bigger = piece | {v for e in marks if piece.intersection(e) for v in e}
            if bigger == piece:
                break
            piece = bigger
        left.difference_update(piece)
        yield piece


def order(disagree, marks, cut):
    labels = {}
    for piece in components(disagree, marks):
        for v in piece:
            labels[v] = (min(piece)[0] > cut, v[1], v[0])
    return sorted(disagree, key=labels.get)


def eligible(s, t):
    return {e for e in edges if all(s[v] != t[v] for v in e) and s[e[0]] == s[e[1]]}


def exponent(s, t, marks):
    # beta = 2 log(2), both fields 1. Marked weight is 2**exponent * 15**len(marks).
    possible = eligible(s, t)
    require(marks <= possible)
    return sum(sum(f.values()) + sum(f[u]*f[v] for u, v in edges)
               for f in (s, t)) - 4*len(possible)


def exchange(s, t, prefix):
    return {v: t[v] if v in prefix else s[v] for v in sites}


def check_paths():
    count = both = 0
    samples = [dict(zip(sites, values)) for values in product((-1, 1), repeat=len(sites))]
    for s, t in product(samples, repeat=2):
        disagree = {v for v in sites if s[v] != t[v]}
        possible = sorted(eligible(s, t))
        for bits in product((False, True), repeat=len(possible)):
            marks = {e for e, bit in zip(possible, bits) if bit}
            large = set()
            for piece in components(disagree, marks):
                # On this patch diameter >= 2 means spanning the three columns.
                if max(piece)[0]-min(piece)[0] == 2:
                    large.update(piece)
            for cut in (0, 1):
                seams = {(u, v) for u, v in marks if u in large and u[0] <= cut < v[0]}
                path = order(disagree, marks-seams, cut)
                for k in range(len(path)):
                    before = set(path[:k])
                    x, y = exchange(s, t, before), exchange(t, s, before)
                    moving = {(u, v) for u, v in marks-seams if (u in before) != (v in before)}
                    kept = marks-seams-moving
                    require(exponent(x, y, kept) == exponent(s, t, marks))
                    recovered = order({v for v in sites if x[v] != y[v]}, kept | moving, cut)
                    require(exchange(x, y, recovered[:k]) == s)
                    require(exchange(y, x, recovered[:k]) == t)
                    require(kept | moving | seams == marks)
                    count += 1
                    both += bool(seams and moving)
    require(both > 0)
    print("Marked path steps, including steps with both deletions:", count, both)


def check_interfaces():
    # Tile (i,j) has bottom-left corner (i,j). All black and white assignments
    # with opposite corner colors are tested, including nonreachable ones.
    n = 4
    tiles = list(product(range(n), repeat=2))
    count = 0
    for bits in product((False, True), repeat=len(tiles)-2):
        black = {tiles[0]} | {u for u, b in zip(tiles[1:-1], bits) if b}
        graph = {}
        for i, j in tiles:
            for a, b in ((1, 0), (0, 1)):
                if i+a == n or j+b == n or ((i, j) in black) == ((i+a, j+b) in black):
                    continue
                u, v = (i+a, j+b), (i+1, j+1)
                if (a == 0) == ((i, j) in black):
                    u, v = v, u
                graph.setdefault(u, []).append((v, (i, j)))
        found = False
        for start in list(graph):
            if start[1] and start[0] != n:
                continue
            x, y = start
            length = 0
            tails = set()
            while graph.get((x, y)):
                (a, b), tail = graph[(x, y)].pop()
                if a < x or b > y:
                    require(tail in black)
                    tails.add(tail)
                length += 1
                x, y = a, b
            if x == 0 or y == n:
                require(length <= 4*len(tails) and length >= start[0]-start[1])
                found = True
                break
        require(found)
        count += 1
    print("Directed-interface colorings checked:", count)


if __name__ == "__main__":
    check_paths()
    check_interfaces()
