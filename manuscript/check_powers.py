#!/usr/bin/env python3
"""Exact vertex check for the dyadic moment estimates in wu.tex.

Run with Python 3, no dependencies. All costs are integer multiples of
1/128 in log base D^(1/3). An endpoint 1 can belong to either side
of the threshold, so the code uses different labels for the two sides.
The program checks exponents only. It does not verify analytic identities.
"""
from itertools import combinations_with_replacement

UNIT = 128
VALUES = (0, 1, 1, 3)
GRID = tuple(range(4))
ABSENT = -1


def v(a):
    return VALUES[a]


def active(a):
    return max(0, v(a) - 1) if a >= 2 else v(a)


def penalty(a):
    # Distance of each exponent from its preferred endpoint.
    return sum(map(active, a))


def states(n):
    for t in combinations_with_replacement(GRID, n-1):
        yield (t[-1],) + tuple(reversed(t))


def roots():
    for n in (3, 4, 5):
        for a in states(n):
            k = v(a[0])
            if n == 3:
                yield a, 4*k
            if n == 4:
                yield a, 2*k + v(a[2]) + v(a[3])
            if n == 5:
                yield a, 3*k + 3*v(a[3])


def emit(state, cost):
    b = tuple(sorted((j for j in state if j != ABSENT), reverse=True))
    if not b or (len(b) > 1 and b[0] == b[1]):
        yield b, cost


def outputs(a, b, allow_mean):
    # A sum of two momenta has the larger scale if they differ.
    # Equal scales allow every drop, including the mean if permitted.
    if a != b:
        return (max(a,b),)
    return ((ABSENT,) if allow_mean else ()) + GRID[:a+1]


def transitions(a):
    k = a[0]
    for s in GRID:
        anti = max(0, v(s)-v(k))
        # Charge the reserve for this field scale even if it is hidden.
        insert = UNIT*(v(k)+v(s)+anti) - active(s)
        for x in outputs(k,s,False):
            yield from emit(a[1:]+(x,s), insert)
        for j in sorted(set(a[1:])):
            rest = list(a[1:])
            rest.remove(j)
            amplitude = min(2*v(s), 3*v(j)-v(s))
            hit = UNIT*(3+v(k)-amplitude+anti) - active(s)
            for x in outputs(k,s,True):
                for y in outputs(j,s,True):
                    yield from emit(tuple(rest)+(x,y), hit)


def gain(a):
    return (3*UNIT//2) * (1-v(a))


def score(a):
    ans = UNIT*(3+v(a[0]))
    if a[0] < 2:
        ans -= UNIT*v(a[0])
        ans += sum(gain(i) for i in a[1:][-2:])
    else:
        if a[-1] >= 2:
            ans -= UNIT
        ans -= 3*UNIT//2 * sum(max(0, v(i)-1) for i in a[1:])
    return ans


def end_cost(a):
    n = len(a)
    h = sum(x >= 2 for x in a)
    if not h:
        return sum(gain(i) for i in a[-4:])
    if h == 2:
        r = (0, 0, 0, 1, 1, 2, 3, 3, 3)[n]
    elif h == 3:
        r = 0 if n <= 4 else 1 if n == 5 else 2
    else:
        r = 0
    if not r:
        return 0
    loss = max(0, sum(v(x) for x in a[1:h])+v(a[h])-h)
    return sum(gain(i) for i in a[-r:]) - (3*UNIT//4)*r*loss


def record(bank, a, cost):
    # Reserve 1/128 of each distance for geometric summation.
    val = cost - penalty(a)
    bank[a] = min(bank.get(a, val), val)


def require_six(values, name):
    if not values:
        return "-"
    cost, item = min(values)
    if cost < 6*UNIT:
        raise ArithmeticError((name, cost, item))
    return f"{cost}/{UNIT}"


def main():
    data = {}
    for a, w in roots():
        record(data, a, UNIT*w)
    print("depth  states   score       terminal     mean       all-low stop")
    for d in range(4):
        nxt = {}
        scores, terminal, means, low = [], [], [], []
        for a, w in data.items():
            if not a:
                means.append((w,a))
                continue
            if d > 0 and not a[0]:
                low.append((w+end_cost(a),a))
            if d == 3:
                terminal.append((w+end_cost(a),a))
                continue
            scores.append((w+score(a),a))
            for b, cost in transitions(a):
                record(nxt, b, w+cost)
        row = [require_six(items, title) for items, title in
               [(scores,"score"),(terminal,"terminal"),(means,"mean"),(low,"low")]]
        print(f"{d:>3}    {len(data):>4}    " + "".join(f"{x:<13}" for x in row))
        data = nxt
    print("All checked vertex costs are at least six, including summation reserves.")


if __name__ == "__main__":
    main()
