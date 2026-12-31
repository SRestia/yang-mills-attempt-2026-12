"""Exact one-step checks for the four-dimensional directional test."""
from fractions import Fraction as F

def bounds(q):
    d = F(1)
    for j in range(4):
        h = (1+q)**(2**j)*d - 1
        assert 0 < h < 1
        b = 1/(1-h*h/2)
        d = d*d*b
    return (b-1)/(q*q), (d-1)/(q*q)

if __name__ == "__main__":
    q = F(47,2000)
    c, d = bounds(q)
    assert c < F(42551, 1000) < 1/q
    assert d < 74
    print("X_next/q^2, D_next/q^2 (ratios minus one)", float(c), float(d))
    # strict inequality in the rational recursion is very close at this choice
    assert bounds(F(23502, 10**6))[0]*F(23502, 10**6) > 1
