"""Exact polynomial identities for the hand proof, using SymPy."""
from fractions import Fraction
import sympy as sp

gamma, x, u = sp.symbols("g x u")
J = 1 + x
b = (1 - gamma) / (2*gamma)
d = 1 / gamma
eta = (1 - J*u) / (1 + gamma*u)
B = (1/J + b*eta) / (1 - eta)
U = (1 + gamma*u) / (1 - u)
L = J*(2 - eta)


def center(z):
    return x*(1 + u*(z + gamma) + d) - (z - 1)*(d - b*J)


def cutoff(z):
    return (z - J)*B - u*(z + gamma)


def identity(lhs, rhs):
    if sp.cancel(lhs - rhs) != 0:
        raise ValueError(f"Failed identity: {lhs} = {rhs}")


def positive_polynomials():
    multipliers = [(1-u)*(1+gamma*u),
                   2*gamma*u*(1-u)*J*(gamma+J),
                   2*gamma*(1+gamma*u)]
    expressions = [U-L, cutoff(U), center(L)]
    return [sp.Poly(sp.cancel(m*e), gamma, x, u, domain=sp.ZZ).as_expr()
            for m, e in zip(multipliers, expressions)]


def verify():
    # The two earlier normalizations of the left side and four-anchor coordinates.
    p, q, C, H = sp.symbols("p q C H")
    identity((H-C)*(q*(1-C)+(q-p)*H) - p*H, (1+H-C)*((q-p)*H-q*C))
    t, beta, mu = sp.symbols("t beta mu")
    Xg, Yg = 1 + 1/(t+beta), t/(t+beta)
    identity((2*Yg-Xg)*(t+beta), t-1-beta)
    scalex = t/((t-1)*(mu+t-1))
    identity((1/scalex)/(t-1), 1 + (mu-1)/t)
    identity((t-1)/t * (mu-1)/(t-1), (mu-1)/t)

    # The right-side comparison at m and the relaxation of K.
    j, k, m, r, w, q0, rho = sp.symbols("J K M R w q rho")
    jQ_at_m = w*j + (q0*r-w*j)*(m-j)/(r-j)
    parallel_at_m = q0*k + w*(m-k)
    identity(jQ_at_m-parallel_at_m, (q0-w)*r/(r-j)*(m-j-k+j*k/r))
    r = k*m/rho
    slope = (m-rho)/(k*m+gamma*rho)
    height = 1 + slope*(m+gamma)
    identity(r/k, 1+slope*(r+gamma))
    identity((height-m)*(k*m+gamma*rho)/m,
             (1+gamma)*(1-rho)-(k-1)*(m-1))
    ratio = ((r/k+b*j)/(r-j))/((height-1)/(m-k))
    identity(ratio, (m+b*j*rho)/((m+gamma)*(m-rho))*(m-k)*(k*m+gamma*rho)/(k*m-j*rho))
    identity((k*m+gamma*rho)/(k*m-j*rho), 1+(gamma+j)*rho/(k*m-j*rho))

    # The scalar contradiction. All three multipliers in positive_polynomials()
    # have positive sign on the specified open domain.
    P, T, C = positive_polynomials()
    F = (gamma+J)**2*u**2 - x*(2*gamma+J)*u - x
    identity(P, F)
    identity(P.subs(u, 1/J), (gamma+J)*(1+gamma-x-2*x*x)/J**2)
    A = 1+gamma+(1-3*gamma)*x
    identity(A, (1-x)*(1+gamma)+2*x*(1-gamma))
    identity(T+C, u*J*(gamma+J)*(2*x*(1-gamma)-u*A))
    u0 = 2*x*(1-gamma)/A
    E = -4*x*gamma**3 + 4*x*x*gamma**2 + (2*x**3+x*x+1)*gamma + 1-3*x*x-2*x**3
    identity(P.subs(u,u0), -x*(1+gamma)*E/A**2)
    identity(sp.diff(E,gamma), -12*x*gamma**2+8*x*x*gamma+2*x**3+x*x+1)
    identity(E.subs(gamma,0), (1+x)**2*(1-2*x))
    identity(E.subs(gamma,1), 2*(1-x)**2)
    identity(E.subs(gamma,2*x*x+x-1), x*(1+x)**2*(2*x-1)**2*(5-8*x*x))

    witnesses = [(sp.Rational(1,2), sp.Rational(1,4), sp.Rational(1,2), (1,1,-1)),
                 (sp.Rational(1,2), sp.Rational(1,2), sp.Rational(5,8), (1,-1,1)),
                 (sp.Rational(1,8), sp.Rational(1,2), sp.Rational(1,2), (-1,1,1))]
    for g0, x0, u1, signs in witnesses:
        params = {gamma:g0, x:x0, u:u1}
        if not 0 < u1 < 1/(1+x0) or not 2*x0*x0+x0 < 1+g0:
            raise ValueError("Pair witness outside the domain")
        if tuple(sp.sign(e.subs(params)) for e in (P,T,C)) != signs:
            raise ValueError("Pair witness has incorrect signs")
    bound = Fraction(140,41) - Fraction(1, 41*(9_679_697+24))
    if bound != Fraction(1_355_160_939,396_868_561) or bound <= Fraction(58,17):
        raise ValueError("Invalid quantitative bound")
    print("All geometric and endpoint identities hold over the rationals.")
    print("Each pair of the three final conditions has a rational witness.")


if __name__ == "__main__":
    verify()
