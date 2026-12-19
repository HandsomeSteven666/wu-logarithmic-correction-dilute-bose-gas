#!/usr/bin/env python3
"""Finite checks on a positive symmetric trigonometric wave function.

This independent algebra test uses exact rational numbers, Haar volume
one on a torus of period 2*pi, and modes in a two-dimensional plane.
It tests signs and multiplicities of identities valid at finite volume
for arbitrary smooth positive symmetric functions. It does not test the
dilute-limit estimates or assert that the test function is an eigenstate.
Run with Python 3.9+ and the standard library.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import perm, comb

N = 5
eps = Q(1, 7)
alpha = N*eps
zero = (0, 0)
vac = (zero,)*N

def add(p, q):
    return (p[0]+q[0], p[1]+q[1])

def neg(p):
    return (-p[0], -p[1])

def dot(p, q):
    return p[0]*q[0]+p[1]*q[1]

def sq(p):
    return dot(p, p)

def combine(p, q):
    return tuple(add(i,j) for i,j in zip(p,q))

def label(i, p, j, q):
    a = list(vac)
    a[i], a[j] = p, q
    return tuple(a)

def equal(name, actual, expected):
    if actual != expected:
        raise ArithmeticError(f"{name}, difference = {actual-expected}")
    print(f"OK    {name}")

modes = ((1,0),(0,1),(1,1))
u = {}
v = {zero: Q(7, 3)}
for i, p in enumerate(modes):
    u[p] = u[neg(p)] = -Q(1,9+i)
    v[p] = v[neg(p)] = Q(1,7+2*i)

# Unnormalized Psi. Its constant mode dominates all the others.
psi = defaultdict(Q)
psi[vac] = 1
for i,j in permutations(range(N),2):
    for k,p in enumerate(modes):
        psi[label(i,p,j,neg(p))] += Q(1,300+41*k)
for i,j,k in permutations(range(N),3):
    for sigma in (-1,1):
        a = list(vac)
        a[i], a[j], a[k] = (sigma,0),(0,sigma),(-sigma,-sigma)
        psi[tuple(a)] += Q(1,1300)
if sum(abs(c) for c in psi.values()) >= 2:
    raise ArithmeticError("positivity check failed")
norm = sum(c*c for c in psi.values())
prob = defaultdict(Q)
for p,c in psi.items():
    for q,d in psi.items():
        prob[combine(p,q)] += c*d

@lru_cache(None)
def moment(waves, types):
    """Expectation of one mixed factorial Fourier monomial.

    n stands for nu, z for a centered slot. Nonzero waves force particle
    labels. A centered zero wave can instead supply a background term.
    """
    forced = tuple(sorted(p for p in waves if p != zero))
    if len(waves) != len(types):
        raise ValueError("arity")
    nmean = sum(p==zero and t=="z" for p,t in zip(waves,types))
    if len(forced) > N:
        return 0
    val = prob.get(tuple(map(neg,forced))+(zero,)*(N-len(forced)),0)
    return (val/norm)*sum(
        comb(nmean,j)*(-alpha)**j*eps**(len(waves)-j)*perm(N,len(waves)-j)
        for j in range(nmean+1)
    )

# Unique wave triples, including those with a zero leg.
triples = {x for p,q in product(u,repeat=2)
           for x in permutations((p,q,neg(add(p,q))))}
T, F = {}, {}
for h in triples:
    t = -sum(dot(p,q)*u.get(p,0)*u.get(q,0)
             for p,q in permutations(h,2))*Q(1,6)
    if t:
        T[h] = t
        F[h] = t/sum(map(sq,h))

# The direct residual derivative D = (grad_1 Psi - B_1 Psi)/i.
# All Fourier vector coefficients below have their common i removed.
D = [defaultdict(Q),defaultdict(Q)]
W = [defaultdict(Q),defaultdict(Q)]
for x,c in psi.items():
    for a in range(2):
        D[a][x] += x[0][a]*c
    for i in range(1,N):
        for p,up in u.items():
            y = combine(x,label(0,p,i,neg(p)))
            for a in range(2):
                D[a][y] -= eps*p[a]*up*c

# Direct construction of W_1/i. The two centered slots use distinct
# particle labels from 2,...,N or background integrations.
for (p,q,r),f in F.items():
    if p==zero:
        continue
    for i,j in product(range(N),repeat=2):
        if i==j and i!=0:
            continue
        if (i==0 and q!=zero) or (j==0 and r!=zero):
            continue
        x = list(vac)
        x[0] = p
        x[i] = add(x[i],q)
        x[j] = add(x[j],r)
        weight = (eps if i else -alpha)*(eps if j else -alpha)
        for a in range(2):
            W[a][tuple(x)] += weight*p[a]*f

# Inner products of W Psi with itself and with the residual derivative.
ww = sw = dd = Q(0)
for a in range(2):
    wp = defaultdict(Q)
    for j,w in W[a].items():
        if w:
            for k,c in psi.items():
                wp[combine(j,k)] += c*w
    ww += sum(c*c for c in wp.values())
    sw += sum(c*wp.get(p,0) for p,c in D[a].items())
    dd += sum(c*c for c in D[a].values())
ww,sw,dd = (alpha*value/norm for value in (ww,sw,dd))

# Verify deletion in a factorial integral including zero modes.
for q in (zero,)+modes:
    y = (q,zero,neg(q))
    left = moment((zero,)+y,"zzzz")
    rhs = -eps*sum(moment(y,t) for t in ("nzz","znz","zzn"))
    equal(f"factorial zero mode for q={q}",left,rhs)

b2 = defaultdict(Q)
for p,q in product(u,repeat=2):
    b2[add(p,q)] -= dot(p,q)*u[p]*u[q]
P = {}
for p in set(b2)|set(u)|set(v):
    x = u.get(p,0)
    P[p] = v.get(p,0)/eps+2*sq(p)*(x-alpha*x*x)-2*eps*b2[p]
kinetic = sum(sq(p[0])*c*c for p,c in psi.items())*alpha/norm
potential = sum(c*moment((p,neg(p)),"nn") for p,c in v.items())/(2*eps)
cubic = sum(t*moment(h,"zzz") for h,t in T.items())
pair = sum(c*moment((p,neg(p)),"zz") for p,c in P.items())/2
equal("two-particle energy square", kinetic+potential,
      alpha**2*P[zero]/2+dd+pair-cubic)

linear = new = hit = Q(0)
old3 = old2 = Q(0)
for (p,q,r),f in F.items():
    linear += alpha*f*sq(p)*u.get(p,0)*moment((p,q,r),"zzz")
    for k,uk in u.items():
        coef = -dot(p,k)*uk*f
        new += coef*moment((add(p,k),q,r,neg(k)),"zzzz")
        y = (add(p,k),add(q,neg(k)),r)
        hit += coef*moment(y,"nnz")
        old3 += coef*moment(y,"zzz")
        if y[0]==zero:
            old2 += alpha*coef*moment(y[1:],"zz")
        if y[1]==zero:
            old2 += alpha*coef*moment((y[0],r),"zz")
equal("splitting the old-label term",hit,old3+old2)
equal("three-particle integration by parts",cubic,
      6*(sw+linear+new)+12*eps*hit)

no_match = one_match = two_matches = Q(0)
for (p,q,r),f in F.items():
    for (s,t,w),g in F.items():
        a = -dot(p,s)*f*g
        if not a:
            continue
        h = add(p,s)
        no_match += a*moment((h,q,r,t,w),"nzzzz")
        one_match += 4*eps*a*moment((h,add(q,t),r,w),"nnzz")
        two_matches += 2*eps**2*a*moment((h,add(q,t),add(r,w)),"nnn")
equal("square with zero, one or two shared labels",
      ww,no_match+one_match+two_matches)

A = sum(f*T[h] for h,f in F.items())
grad = sum(sq(h[0])*f*f for h,f in F.items())
J = sum(f*(-dot(p,q)*u.get(q,0)+sq(p)*u.get(p,0))*u.get(r,0)
        for (p,q,r),f in F.items())
lap = sum(f*sq(q)*u.get(q,0)*u.get(r,0) for (p,q,r),f in F.items())
equal("three equal gradient integrals",A,3*grad)
equal("scalar reduction of the mixed contraction",J,2*lap-A)
for name,value in (("one coincidence",one_match),("two coincidences",two_matches),
                   ("no coincidences",no_match),("old-label pair",old2),
                   ("old-label triple",old3),("linear",linear),("new",new),
                   ("score",sw),("scalar A",A),("scalar J",J)):
    if not value:
        raise ArithmeticError(f"test data degenerate for {name}")


# Independent check of the *ordinary*, rather than factorial,
# fourth moment identity. Translation invariance fixes the center at 0.
def multiply(a, b):
    ans = defaultdict(Q)
    for p,c in a.items():
        for q,d in b.items():
            if c and d:
                ans[combine(p,q)] += c*d
    return dict(ans)

def inner_real(a, b):
    # Normalized spatial integral of a*b (no conjugation).
    return sum(c*b.get(tuple(map(neg,p)),0) for p,c in a.items())/norm

def single(i,p):
    return vac[:i]+(p,)+vac[i+1:]

def density(p):
    if p == zero:
        return {}
    return {single(i,p): eps for i in range(N)}

phi = {(1,0): Q(1,2), (-1,0): Q(1,2)}
Z = {k:c*value for p,c in phi.items() for k,value in density(p).items()}
G1 = {p: p[0]*c/(sq(p)*(1-2*alpha*u[p])) for p,c in phi.items()}
test = {single(0,p): c for p,c in G1.items()}
dphi = {single(0,p): p[0]*c for p,c in phi.items()}
nonlinear = defaultdict(Q)
for p,g in G1.items():
    for q,b in u.items():
        poly = multiply(density(add(p,q)),density(neg(q)))
        for k,value in poly.items():
            nonlinear[k] -= g*q[0]*b*value
Z2 = multiply(Z,Z)
Z3 = multiply(Z,Z2)
four = inner_real(multiply(Z2,Z2),prob)
four_score = -2*alpha*inner_real(multiply(Z3,test),multiply(D[0],psi))
four_hit = -3*eps*alpha*inner_real(multiply(Z2,multiply(test,dphi)),prob)
four_new = 2*inner_real(Z3,multiply(nonlinear,prob))
equal("ordinary fourth moment integration by parts",four,
      four_score+four_hit+four_new)
if not all((four_score, four_hit, four_new)):
    raise ArithmeticError("test data degenerate in fourth moment identity")
print(f"All checks passed. Wave function has {len(psi)} Fourier modes.")
