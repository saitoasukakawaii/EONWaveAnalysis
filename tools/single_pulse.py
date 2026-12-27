"""Causal linear pulse in Boileau et al. (2015), section 4.1, SI throughout."""
from math import erf, exp, fsum, pi, sqrt

length, radius, thickness, young = 10., .01, .0015, 400000.
rho, profile = 1050., 9
area = pi*radius**2
speed = sqrt(2*young*thickness/(3*rho*radius))
z0 = rho*speed/area
height, center, width = 1e-6, .05, .01


def decay(mu):
    return (profile+2)*pi*mu/(rho*area)


def inflow(t):
    return height*exp(-((t-center)/width)**2) if t >= 0 else 0.


def simple_wave(t, x):
    """Shock-free, inviscid, forward characteristic with prescribed flow."""
    if not (0 <= x <= length and 0 <= t <= 1.7):
        raise ValueError("outside inviscid reference range")
    u = 0.
    for _ in range(24):
        departure = t-x/(speed+1.25*u)
        new = inflow(departure)/(area*(1+u/(4*speed))**4)
        if abs(new-u) <= 2e-13*height/area:
            return rho*new*(speed+.125*new), inflow(departure)
        u = new
    raise ArithmeticError("simple wave contraction failed")


def moments(lo, hi, n):
    # Moments of y^j exp(-y^2) between the two Gaussian pulse limits.
    v = [sqrt(pi)/2*(erf(hi)-erf(lo))]
    left, right = exp(-lo**2), exp(-hi**2)
    for j in range(n):
        v.append((left-right+j*v[j-1])/2)
        left *= lo
        right *= hi
    return v


def solution(t, x, mu):
    """Pressure and flow. Series truncation is specific to this test's b*t <= 0.72."""
    a, b = x/speed, decay(mu)
    if not (0 <= x <= length and 0 <= t <= 1.7 and 0 <= mu <= .004):
        raise ValueError("outside single-pulse reference range")
    if t < a:
        return 0., 0.
    front = exp(-b*a)*inflow(t-a)
    if not b or t == a:
        return z0*front, front
    # Inlet time w = c + width*y. Complete the square in
    # exp(-b*(t-w)) * exp(-((w-center)/width)^2).
    c = center+.5*b*width**2
    scale = height*width*exp(-b*(t-center)+(.5*b*width)**2)
    d = t-c
    v = moments(-c/width, min(9., (t-a-c)/width), 17)
    # u = b^2/4 * ((t-w)^2-a^2), polynomial in y.
    u0, u1, u2 = .25*b*b*(d-a)*(d+a), -.5*b*b*d*width, (.5*b*width)**2
    poly = [1.]
    pressure, flow = 0., 0.
    for k in range(9):
        # Integrate u^k/(k!)^2 against the Gaussian for I0 and
        # b/(2(k+1)) times the same polynomial for I1(b*r)/r.
        integral = fsum(p*v[j] for j,p in enumerate(poly))
        first = fsum(p*v[j+1] for j,p in enumerate(poly))
        gain = .5*b/(k+1)
        pressure += integral+gain*(d*integral-width*first)
        flow += gain*a*integral
        if k < 8:
            padded = [0.,0.]+poly+[0.,0.]
            poly = [(u0*z+u1*y+u2*x0)/(k+1)**2
                    for x0,y,z in zip(padded,padded[1:],padded[2:])]
    return z0*(front+b*scale*pressure), front+b*scale*flow
