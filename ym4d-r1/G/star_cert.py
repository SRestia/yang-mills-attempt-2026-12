"""Rational check for the SU(2) four-dimensional star estimate. No input."""
from fractions import Fraction as F
from math import comb, factorial

ORDER = 48
B = F(2,5)

def star_series():
    # b^n u^k scaled by 2^n n! (n+1)!, u=|Gaussian|^2/2.
    poly = {}
    for n in range(ORDER+1):
        catalan = comb(2*n+2, n+1)//(n+2)
        poly[n] = [(-1)**(n-k) * catalan * comb(n,k)
                   * (factorial(n+1)//factorial(k+1)) for k in range(n+1)]

    def square(src):
        out = {}
        for n in range(ORDER+1):
            a = [0]*(n+1)
            for i in range(n//2+1):
                j = n-i
                # In general the ratio (n+1)! / ((i+1)! (j+1)!) is rational.
                for k,lk in enumerate(src[i]):
                    coeff = lk * comb(n,i) * factorial(n+1) * (1 if i==j else 2)
                    denom = factorial(i+1)*factorial(j+1)
                    for l,rl in enumerate(src[j]):
                        a[k+l] += F(coeff * rl, denom)
            out[n] = a
        return out

    series = square(square(poly))
    return [sum(c*factorial(k+1) for k,c in enumerate(series[n]))
            / (2**n * factorial(n) * factorial(n+1)) for n in range(ORDER+1)]

def certify():
    c = star_series()
    assert c[:4] == [1,0,3,2] and min(c)>=0
    partial = sum(n*(n-1)*v*B**(n-2) for n,v in enumerate(c) if n>=2)/24
    tail = 24*(24*B)**(ORDER-1)/factorial(ORDER-1)/(1-24*B/ORDER)
    assert partial + tail < F(231,100)
    assert F(1733,1000)**2 > 3 and F(3163,1000)**2 > 10
    L = F(7,8)/(3-F(1733,2000)*(2+F(3163,1000))*B)
    C = F(231,100)/(1+3*B**2-2*B**3)
    k2 = B**2*8*L*C
    assert L < F(723,1000) and C < F(171,100)
    assert k2 < F(126,100)**2
    assert 2 - F(1733,1000)*B - F(126,100)*F(1021,1000) > F(1,50)
    print("M''(2/5)/24 partial", float(partial), "absolute tail <=", float(tail))
    print("L upper", float(L), "C upper", float(C), "k^2 upper", float(k2))
    print("Exact checks passed.")

if __name__ == "__main__":
    certify()
