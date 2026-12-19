#!/usr/bin/env python3
"""Second, exhaustive check of the three-step power inequalities.

The state is sorted in INCREASING order. Exponents here are powers
of T (not costs), multiplied by 128. The goal is <= -768. Shared
transition formulas are cached, but path weights are never merged.
This is an independent implementation using only the standard library.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, product

choices = range(4)         # 1, T slow, T fast, D
background = -1
scale = (0, 128, 128, 384)
log_eps = -384
log_X = -192
log_Rcal = -384
target = 2*log_eps


def reserve(items):
    return items.count(1)+2*items.count(3)


def paths_of_length_zero():
    for n in (3, 4, 5):
        for a in combinations_with_replacement(choices,n):
            if a[-1]!=a[-2]:
                continue
            k = scale[a[-1]]
            if n==3:
                p = -4*k
            elif n==4:
                p = -sum(scale[j] for j in a)
            else:
                p = -3*(k+scale[a[1]])
            yield a,p+reserve(a)


@lru_cache(None)
def allowed(old, field, means):
    # Triangle constraint: the maximum among old, field, output
    # must occur at least twice. A background has zero momentum.
    options = range(background if means else 0,4)
    return tuple(out for out in options if
                 (old,field,out).count(max(old,field,out)) >= 2)


def outgoing(a):
    hi, rest = a[-1], a[:-1]
    k = scale[hi]
    for h in choices:
        s = scale[h]
        prefactor = -k+min(0,k-s)+reserve((h,))
        for b in allowed(hi,h,False):
            nxt = tuple(sorted(rest+(b,h)))
            if nxt[-1] == nxt[-2]:
                extra = reserve((h,))+reserve(nxt)
                yield nxt,prefactor-s+reserve(nxt),extra
        for other in set(rest):
            smaller = list(rest)
            smaller.remove(other)
            power = prefactor+log_eps+min(2*s,3*scale[other]-s)
            for x,y in product(allowed(hi,h,True),allowed(other,h,True)):
                nxt = tuple(sorted(smaller+[j for j in (x,y) if j!=background]))
                if not nxt or (len(nxt)>1 and nxt[-1]==nxt[-2]):
                    extra = reserve((h,))+reserve(nxt)
                    yield nxt,power+reserve(nxt),extra


@lru_cache(None)
def edges(a):
    return tuple(outgoing(a))


def slow_gain(a,n):
    return n*log_X+3*sum(scale[j] for j in a[:n])//2


@lru_cache(None)
def score_power(a):
    count = sum(i>=2 for i in a)
    if count==0:
        return log_Rcal+slow_gain(a,min(len(a)-1,2))
    return (log_Rcal-scale[a[-1]]+128*(count==len(a))+
            sum(log_eps+3*scale[i] for i in a[:-1] if i>=2)//2)


@lru_cache(None)
def end_power(a):
    n = len(a)
    count = sum(i>=2 for i in a)
    if count==0:
        return slow_gain(a,min(4,n))
    if count>=4:
        return 0
    slow = n-count
    take = (0,1,1,2,3,3,3)[slow] if count==2 else (0,0,1,2,2,2)[slow]
    if take==0:
        return 0
    factor = count*log_eps+3*sum(scale[i] for i in a[slow-1:-1])
    return slow_gain(a,take)+take*max(0,factor)//4


def main():
    visits = Counter()
    highest = {}
    report = Counter()

    def check(d,category,power,a,charged):
        if power>target:
            raise ArithmeticError((d,category,power,a))
        # Stronger dichotomy in Appendix B, before summation reserves.
        uncharged = power-charged
        if not (uncharged<=target-64 or
                (uncharged<=target and charged==0)):
            raise ArithmeticError(("Appendix B",d,category,uncharged,charged,a))
        if charged>58:
            raise ArithmeticError(("summation reserve",charged))
        report["stops"] += 1
        if uncharged == target:
            report["critical"] += 1
        key = (d,category)
        highest[key] = max(highest.get(key,-10**8),power)

    def walk(state,power,d,charged,prior=0,old_length=0):
        visits[d] += 1
        excess = -power+charged-sum(scale[s] for s in state)
        if (excess%128 or excess<prior or
             (len(state)<old_length and excess-prior<3*128)):
            raise ArithmeticError(("excess",state,prior,excess))
        if not state:
            check(d,"empty",power,state,charged)
            return
        if d>0 and not state[-1]:
            check(d,"low",power+end_power(state),state,charged)
        if d==3:
            h = sum(i>=2 for i in state)
            check(d,f"end h={h}",power+end_power(state),state,charged)
            return
        kind = "slow" if state[-1]<2 else "fast" if state[0]>=2 else "mixed"
        check(d,"score "+kind,power+score_power(state),state,charged)
        for other,delta,extra in edges(state):
            walk(other,power+delta,d+1,charged+extra,excess,len(state))

    for a,power in paths_of_length_zero():
        walk(a,power,0,reserve(a))
    for d in range(4):
        print(f"depth {d}    {visits[d]} path prefixes")
        for (stage,category),power in sorted(highest.items()):
            if stage==d:
                print(f"    {category:<14} minimum cost {-power}/128")
    print("Every enumerated path satisfies the required inequality.")
    print("Appendix B invariant and dichotomy passed at",report["stops"],
          "stops, including",report["critical"],"with raw cost six.")


if __name__=="__main__":
    main()
