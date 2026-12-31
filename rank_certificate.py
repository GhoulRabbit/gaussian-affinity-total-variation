"""Finite comparisons for the ranks of centered Gaussian pairs.

Use Python 3.8 or later. All bounds in this file use integer arithmetic.
An interval [lo,hi] represents the closed interval [lo/S,hi/S].
The fixed precision controls rounding widths and never truncates a bound inward.
"""
from math import isqrt

S = 10**55


def check(condition):
    if not condition:
        raise ArithmeticError("failed enclosure or comparison")


def ceil_div(a, b):
    return (a+b-1)//b


class Interval:
    """Nonnegative intervals with outward rounding at every step."""

    def __init__(self, lo, hi):
        check(hi >= lo >= 0)
        self.lo, self.hi = lo, hi

    def __add__(x, y):
        return Interval(x.lo+y.lo, x.hi+y.hi)

    def __sub__(x, y):
        return Interval(x.lo-y.hi, x.hi-y.lo)

    def __mul__(x, y):
        return Interval(x.lo*y.lo//S, ceil_div(x.hi*y.hi, S))

    def __truediv__(x, y):
        check(y.lo > 0)
        return Interval(x.lo*S//y.hi, ceil_div(x.hi*S, y.lo))

    def sqrt(x):
        return Interval(isqrt(x.lo*S), isqrt(x.hi*S)+1)

    def __pow__(x, n):
        check(n >= 0)
        result = integer(1)
        while n:
            if n % 2:
                result = result*x
            n //= 2
            if n:
                x = x*x
        return result


def integer(n):
    return Interval(n*S, n*S)


ONE, TWO = integer(1), integer(2)


def atan_inv(d):
    # Pair the first 50 terms of the alternating series for arctan(1/d).
    value = integer(0)
    for j in range(0, 50, 2):
        value = value+ONE/integer((2*j+1)*d**(2*j+1))
        value = value-ONE/integer((2*j+3)*d**(2*j+3))
    return value+Interval(0,ceil_div(S, 101*d**101))


PI = integer(16)*atan_inv(5)-integer(4)*atan_inv(239)


def exp(x):
    # At t <= 1 the omitted tail is bounded by twice the last term.
    t = x/integer(128)
    check(t.hi <= S)
    term = value = ONE
    for i in range(1,55):
        term = term*t/integer(i)
        value = value+term
    return (value+Interval(0,2*term.hi))**128


def log1p(z):
    # log(1+z) = 2 arctanh(z/(2+z)).
    r = z/(TWO+z)
    check(3*r.hi < S)
    term, value = r, integer(0)
    for j in range(62):
        value = value+term/integer(2*j+1)
        term = term*r*r
    return TWO*(value+Interval(0,ceil_div(2*term.hi,125)))


def gamma_cdf(m,x):
    # Shape a=m/2. The positive power series follows from the recurrence
    # F_a(x) = f_{a+1}(x) + F_{a+1}(x) for unit-rate gamma laws.
    a = integer(m)/TWO
    gamma = ONE if m % 2 == 0 else PI.sqrt()
    for j in range(m,0,-2):
        gamma = gamma*integer(j)/TWO
    term = value = ONE
    for j in range(1,201):
        term = term*x/(a+integer(j))
        value = value+term
    check(2*x.hi < (a+integer(201)).lo)
    series = value+Interval(0,2*term.hi)
    return (x**m).sqrt()/(gamma*exp(x))*series


def variation(m,k):
    a = integer(m)/TWO
    x = k/a
    z = (ONE-ONE/exp(TWO*x)).sqrt()
    u = a*(x+log1p(z))/z
    return gamma_cdf(m,(ONE+z)*u)-gamma_cdf(m,(ONE-z)*u)


def skipped_rank():
    print("At k=399/500, lower and upper bounds scaled by 10^15")
    for m in range(1,4):
        u = variation(m,integer(399)/integer(500))
        print(m,u.lo*10**15//S,ceil_div(u.hi*10**15,S))
        if m == 2:
            check(u.hi*10**6 < 794162*S)
        else:
            check(u.lo*10**6 > (794165 if m == 1 else 794164)*S)



def coefficient_checks():
    """Taylor data used to control the strict concavity at large rank."""
    from fractions import Fraction as F
    from math import factorial

    # Only terms through degree 10 are needed, including division by y.
    d = 11

    def add(x,y):
        return [a+b for a,b in zip(x,y)]

    def times(x,r):
        return [r*a for a in x]

    def product(x,y):
        return [sum(x[j]*y[i-j] for j in range(i+1)) for i in range(d)]

    def compose(coefficients, series):
        check(series[0] == 0)
        value = [F(0)]*d
        for c in reversed(coefficients):
            value = product(value,series)
            value[0] += c
        return value

    def logarithm(series):
        check(series[0] == 1)
        u = [F(0)]+series[1:]
        return compose([F(0)]+[F((-1)**(i+1),i) for i in range(1,d)],u)

    e = [F((-2)**i,factorial(i)) for i in range(d+1)]
    v = [F(0)]+[-x for x in e[1:d]]
    g = times(logarithm(times(e[1:],F(-1,2))),F(-1,2))
    q = compose([F(1,2*i+1) for i in range(d)],v)
    j = add(q,times(logarithm(q),-1))[1:]
    check(g[:4] == [0,F(1,2),F(-1,12),0])
    check(j[:4] == [0,F(2,9),F(-4,405),F(-134,14175)])
    check(max(abs(x) for x in g[4:10]+j[4:10]) < F(1,300))

    # If M'(t)=exp(-t)/sqrt(pi*t), (M' S)'/M' = S'-(1+1/(2t))S.
    def weighted_derivative(s):
        check(s[0] == 0)
        return [(F(i+1)-F(1,2))*s[i+1]-s[i] for i in range(d-1)]

    p = [F(-1,12),F(1,2),F(-2,9)]+[F(0)]*8
    r = [0,0,F(-1,6),F(8,405)]+[F(0)]*7
    s1 = [0,F(-1,6),F(2,9)]+[F(0)]*8
    s2 = [0,F(1,144),F(-5,216),F(2,135),F(-2,81)]+[F(0)]*6
    check(weighted_derivative(s1) == p[:-1])
    check(weighted_derivative(times(s2,2)) == add(product(p,p),r)[:-1])
    print("Taylor coefficients and both derivative integrals verified exactly.")


def rank_order():
    print("Rank and certified lower margin scaled by 10^12, rounded down")
    lower = S
    for m in range(3,65):
        k = integer(3)/integer(4)+integer(9*m)/integer(40*(m*m+m+3))
        u = variation(m,k)
        previous = 1 if m == 3 else m-1
        margin = u.lo-max(variation(previous,k).hi,variation(m+1,k).hi)
        check(margin*10**10 > 4*S)
        lower = min(lower,margin)
        print(m,margin*10**12//S)
    print("All 62 comparisons exceed 4e-10.")
    print("Minimum certified margin times 10^15, rounded down:",lower*10**15//S)


if __name__ == "__main__":
    skipped_rank()
    coefficient_checks()
    rank_order()
