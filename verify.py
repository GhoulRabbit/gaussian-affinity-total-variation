"""Independent numerical checks for the Gaussian affinity and moment formulas.

Python standard library only. The proofs use no numerical assumptions.
"""
from math import (asin, asinh, atanh, cos, erf, exp, expm1, fsum, gamma,
                  hypot, lgamma, log, log1p, pi, sin, sqrt, tanh)
from cmath import exp as cexp, log as clog

G = sqrt(2/pi)


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def bisect(f, left, right):
    x, y = f(left), f(right)
    check(x*y <= 0, 'root not bracketed')
    for _ in range(62):
        mid = (left + right) / 2
        value = f(mid)
        if value == 0:
            return mid
        if x*value <= 0:
            right = mid
        else:
            left, x = mid, value
    return (left + right) / 2


def simpson(f, left, right, n=4096):
    """Composite Simpson integration with an even number of subintervals."""
    check(n % 2 == 0, 'quadrature parity')
    h = (right-left)/n
    return h/3 * (f(left)+f(right)+fsum(
        (4 if j % 2 else 2)*f(left+j*h) for j in range(1,n)))


def normal(x):
    return 0.5 * (1 + erf(x / sqrt(2)))


def density(x):
    return exp(-0.5*x*x) / sqrt(2*pi)


def shape_root():
    z = bisect(lambda x: atanh(x)-3*x, 0.1, 0.999999)
    return z, -log1p(-z*z)/4


Z0, K0 = shape_root()


def coordinates(k, t):
    """t is the fraction of the prescribed k supplied by the variance term."""
    z = sqrt(-expm1(-4*k*t))
    r = exp(-4*k*t)
    c = r*k*(1-t)/(z*z)
    u = atanh(z)/(2*z) + c/r
    return z, c, u


def one_pair(k, t):
    if t == 0:
        return erf(sqrt(k))
    z, c, u = coordinates(k, t)
    def mass(s):
        # Under tilt s, the normal mean and variance are sqrt(2c)/r and 1/r.
        r = 1-s*z
        a, b = sqrt(2*u*r), sqrt(2*c/r)
        return normal(a-b) - normal(-a-b)
    return mass(-1) - mass(1)


def best_fraction(k):
    if k <= 0.5:
        return 0
    if k >= K0:
        return 1
    def equation(t):
        _, c, u = coordinates(k,t)
        v = 2*sqrt(c*u)
        return v/tanh(v) - 1 - 2*c
    return bisect(equation, 1e-5, 1-1e-5)


def check_affinity():
    crossing = bisect(lambda k: one_pair(k,1)-one_pair(k,0), 0.5, K0)
    print('Gaussian total variation at affinity exp(-k)')
    print('critical z, k and 1D crossing: %.10f %.10f %.10f' % (Z0,K0,crossing))
    print('k          lower       upper       variance fraction')
    costs = (0.001,0.05,0.2,0.45,0.5,0.53,0.6,0.7,0.8,0.9,1,1.1,1.14,1.2,1.6,2)
    for k in costs:
        t = best_fraction(k)
        hi = one_pair(k,t)
        lo = 2/pi * asin(sqrt(-expm1(-2*k)))
        h = sqrt(-expm1(-k))
        check(2*sqrt(2)/pi*h < lo < hi < 2/sqrt(pi)*h, 'linear bounds')
        # Independent quadrant integration for correlation +/-z.
        slope = sqrt(expm1(2*k))
        direct = 4*simpson(lambda x: density(x)*normal(slope*x),0,11,8192) - 1
        check(abs(direct-lo)<1e-9, 'bivariate equality')
        grid = [one_pair(k,i/600) for i in range(601)]
        check(max(grid)<=hi+1e-10 and min(grid)>=lo-1e-10,'one-dimensional sweep')
        check(abs(min(grid)-min(grid[0],grid[-1]))<1e-10,'one-dimensional minimum')
        check((grid[0] > grid[-1]) == (k < crossing),'one-dimensional ordering')
        print('%-9.4f  %.8f  %.8f  %.8f' % (k,lo,hi,t))
    print('Passed %d bivariate integrals and %d univariate comparisons.' %
          (len(costs), len(costs)*601))


def check_mixed_pairs():
    """Compute overlap independently using the characteristic function."""
    total = 0
    for j in range(1,25):
        terms = [(0.67*sin(i+j*1.7), 0.16*(1+cos(2*i+j))) for i in range(1,6)]
        sigma = 0.25 + 0.05*(j%7)
        k = 0.5*sigma*sigma
        threshold = 0.
        for z,c in terms:
            r = 1-z*z
            k += -0.25*log(r)+c*z*z/r
            threshold += 0.5*atanh(z) + c*z/r

        def integrand(t):
            value = -1j*t*threshold-0.5*sigma*sigma*t*t
            for z,c in terms:
                w = 1j*t*z
                value += -0.5*clog(1-w)+c*w/(1-w)
            return cexp(value).real/(1+t*t)
        L = 2/pi*simpson(integrand,0,12/sigma,4096)
        tv = 1-exp(-k)*L
        lo = 2/pi*asin(sqrt(-expm1(-2*k)))
        hi = one_pair(k,best_fraction(k))
        check(lo < tv < hi,'mixed Gaussian pair')
        total += 1
    print('Passed %d mixed mean and covariance tests by characteristic functions.' % total)



def check_covariances():
    """Use angular integration of the likelihood region in two dimensions."""
    cstar = 2*(normal(sqrt(2*log(2)))-normal(sqrt(log(2))))
    def cost(x):
        return log1p(x*x/(4*(1+x)))/4

    def rank_two(k):
        z = sqrt(-expm1(-2*k))
        u = atanh(z)/z
        return exp(-(1-z)*u)-exp(-(1+z)*u)

    # For independent standard normals the squared radius has density exp(-r/2)/2.
    def radial_mass(h,T):
        if h > 0:
            return 1 if T <= 0 else exp(-T/(2*h))
        if h < 0:
            return 0 if T >= 0 else -expm1(-T/(2*h))
        return 1 if T < 0 else 0

    values = (-.98,-.7,-.25,-.03,0.,.06,.25,.55,.8,1.,2.5,5.)
    count = 0
    for i,x in enumerate(values):
        for y in values[:i+1]:
            if x == y == 0:
                continue
            T = log1p(x)+log1p(y)

            def difference(theta):
                w = cos(theta)**2
                b = w*x+(1-w)*y
                a = w*x/(1+x)+(1-w)*y/(1+y)
                return radial_mass(b,T)-radial_mass(a,T)

            tv = (2/pi)*simpson(difference,0,pi/2,8192)
            s = min(1.,hypot(x,y))
            k = cost(x)+cost(y)
            lo = (2/pi)*asin(sqrt(-expm1(-2*k)))
            hi = max(one_pair(k,1.),rank_two(k))
            check(lo-2e-8 <= tv <= hi+2e-8,'centered rank comparison')
            check(cstar*s-2e-8 <= tv < s,'relative covariance constants')
            if x == y:
                check(abs(tv-rank_two(k))<1e-9,'rank-two test')
            if x*y == 0:
                check(abs(tv-one_pair(k,1.))<1e-9,'rank-one test')
            count += 1
    print('Passed %d covariance tests by angular integration.' % count)
    print('Optimal relative covariance factor: %.11f' % cstar)

def check_unequal():
    """Recover the monotone auxiliary function by integration in log coordinates."""
    total = 0
    for a,b in ((.1,.2),(.2,1),(.5,1.5),(1,2),(2.5,7),(6,15)):
        previous = 0
        for t in (0.01,0.05,0.3,1,3,10,100):
            n = 4096
            left, right = -44/a, 5.
            step = (right-left)/n
            values = []
            for j in range(n):
                v = left+(j+0.5)*step
                x = exp(v)
                weight = exp(a*v + (b-1)*log(x+t) - x)
                values.append((x,weight))
            w = fsum(v for x,v in values)
            m = fsum(x*v for x,v in values)/w
            var = fsum((x-m)**2*v for x,v in values)/w
            p = a*t/m
            g = var/m
            f = p*g/(p+a+b)
            check(abs(g-(a+b+p-(1+p/a)*m))<1e-8,'unequal-shape identity')
            check(previous < f < 1,'monotonicity on the test grid')
            previous = f
            total += 1
    print('Passed %d independent unequal-shape level integrals.' % total)


def square_moment(threshold, linear):
    # E|g^2/2 + linear*g - threshold| via the two zeros.
    m = 0.5-threshold
    width = sqrt(2*threshold + linear*linear)
    a, b = -linear-width, -linear+width
    negative = (m*(normal(b)-normal(a)) + (a*density(a)-b*density(b))/2
                + linear*(density(a)-density(b)))
    return (m-2*negative)/sqrt(0.5+m*m+linear*linear)


def check_moments():
    def equation(t):
        return 4*(0.5-t)*sqrt(t/pi)*exp(-t) - 1 + 2*erf(sqrt(t))
    t = bisect(equation,0.,0.5)
    m = square_moment(t,0.)
    print('Real polynomial threshold and sharp ratio: %.11f %.11f' % (2*t,m))
    check(abs(m-0.5494262260342782)<1e-13,'unrestricted minimum')
    for threshold in (-0.5,-0.2,0,0.06,t,0.25,0.5,1,3):
        for linear in (0,.05,.25,.75,1,3):
            if 2*threshold + linear*linear > 0:
                check(square_moment(threshold,linear)>=m-1e-12,'shifted polynomial')
    a = 0.5
    b = a-t
    V = a+b*b
    lower = m*V*(1+b)/(8*a*(a+1))
    upper = m*b*(1+b)/(2*t)

    def shift_ratio(delta, ell, power):
        d2 = 2-2*(a+b*(b-delta))/sqrt(V*(a+(b-delta)**2+ell*ell))
        return (square_moment(t+delta,ell)-m)/d2**(power/2)

    ell = 0.01
    check(abs(shift_ratio(-b*ell*ell/(2*a),ell,4)-lower)<0.001,'quartic shifted square')
    check(abs(shift_ratio(0.0001,0,2)-upper)<0.002,'quadratic shifted square')
    print('Shifted square stability constants: %.9f %.9f' % (lower,upper))

    x = 0.02
    d2 = 2-2/hypot(1,x)
    f = G*(G*exp(-x*x/2)+x*erf(x/sqrt(2)))/hypot(1,x)
    check(abs((f-G*G)/d2**2 - 1/(6*pi)) < 1e-4,'centered quartic ratio')

    def product_change(t):
        # Conditional on g, gY+tZ has standard deviation sqrt(g^2+t^2).
        # Divide the increment by t^2 and set g=t*sinh(u).
        def integrand(u):
            x = 0.5*t*(exp(u)-exp(-u))
            return 0.5*(1+exp(-2*u))*exp(-x*x/2)
        s = hypot(1,t)
        return G*G*(simpson(integrand,0,asinh(12/t)) - 1/(s+1))/s
    slope = (product_change(1e-5)-product_change(1e-4))/log(10)
    check(abs(slope - 1/pi)<1e-6,'centered logarithmic coefficient')
    print('Centered stability constants: %.9f %.9f' % (1/(6*pi),1/pi))

    shape = 500
    central = 2*exp((shape-.5)*log(shape)-shape-lgamma(shape))
    paired = sqrt(2/(pi*shape))*exp(lgamma(shape+.5)-lgamma(shape))
    noncentral = square_moment(.5,sqrt(2*shape))
    ratios = ((G-noncentral)*(.5+2*shape)**2/(6*(.5+4*shape)),
              (G-central)*shape/6, (G-paired)*shape/3)
    targets = (G/96,G/72,G/24)
    check(max(abs(a-b) for a,b in zip(ratios,targets))<2e-5,'fourth cumulant constants')
    print('Upper deficit ratios in the limit: %.9f %.9f %.9f' % targets)


if __name__ == '__main__':
    check_affinity()
    check_mixed_pairs()
    check_covariances()
    check_unequal()
    check_moments()
    print('All diagnostic checks passed.')

