"""Independent exact open-cell decomposition of the three scalar inequalities."""
from itertools import combinations
import sympy as sp
from check_algebra import gamma, x, u, positive_polynomials


def irreducible_factors(expressions, variables):
    pool = set()
    for expression in expressions:
        poly = sp.Poly(expression, *variables)
        if poly.total_degree() == 0:
            continue
        for factor, _ in poly.factor_list()[1]:
            normalized = factor.monic().clear_denoms(convert=True)[1].primitive()[1]
            pool.add(normalized.as_expr())
    return sorted(pool, key=sp.srepr)


def project(factors, variable, remaining):
    data, varying = [], []
    for factor in factors:
        poly = sp.Poly(factor, variable)
        if poly.degree() == 0:
            data.append(factor)
            continue
        varying.append(poly)
        data.append(poly.LC())
        if poly.degree() > 1:
            data.append(poly.discriminant())
    data.extend(f.resultant(g) for f, g in combinations(varying, 2))
    return irreducible_factors(data, remaining)


def sectors(expressions, variable, lo, hi):
    integer_polys = []
    for expression in expressions:
        poly = sp.Poly(expression, variable)
        if poly.is_zero:
            raise ValueError("Nullification in an open cell")
        if poly.degree() > 0:
            integer_polys.append(poly.clear_denoms(convert=True)[1])
    if not integer_polys:
        return [(lo+hi)/2]
    isolated = sp.polys.polytools.intervals(integer_polys, eps=sp.Rational(1,10**4),
                                             inf=lo, sup=hi, strict=True)
    roots = [(a,b) for (a,b),_ in isolated if a != hi and b != lo]
    lefts = [lo] + [b for a,b in roots]
    rights = [a for a,b in roots] + [hi]
    if not all(a < b for a,b in zip(lefts,rights)):
        raise ArithmeticError("Root intervals are not strictly separated")
    return [(a+b)/2 for a,b in zip(lefts,rights)]


def verify():
    domain = [gamma, 1-gamma, x, 1-x, 1+gamma-2*x*x-x, u, 1-u*(1+x)]
    tests = positive_polynomials()
    full = irreducible_factors(domain+tests, (gamma,x,u))
    middle = project(full, u, (gamma,x))
    bottom = project(middle, x, (gamma,))
    low, high = sp.Integer(0), sp.Integer(1)
    counts = [0,0,0,0]
    for g0 in sectors(bottom, gamma, low, high):
        counts[0] += 1
        rows = [p.subs(gamma,g0) for p in middle]
        for x0 in sectors(rows, x, low, high):
            counts[1] += 1
            point = {gamma:g0, x:x0}
            if not all(p.subs(point) > 0 for p in domain[:5]):
                continue
            counts[2] += 1
            values = [p.subs(point) for p in tests]
            for u0 in sectors(values, u, low, 1/(1+x0)):
                counts[3] += 1
                if all(p.subs(u,u0) > 0 for p in values):
                    raise ValueError(f"Feasible sample: {(g0,x0,u0)}")
    print("Projection factor counts (3, 2, 1 variables):", len(full),len(middle),len(bottom))
    print("Open sectors (first, second, admissible second, admissible third):", *counts)
    if tuple(counts) != (21,163,130,523):
        raise ValueError("Unexpected cell counts")
    print("No open sector is feasible.")


if __name__ == "__main__":
    verify()
