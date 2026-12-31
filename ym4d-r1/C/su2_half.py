"""Rational verifier for the strong-coupling SU(2) bound at x=1/2."""
from fractions import Fraction as Q
from math import factorial

def exp_lower(x,n=12):
    return sum(x**j/factorial(j) for j in range(n+1))

def exp_upper(x,n=12):
    assert 0<=x<n+2
    return exp_lower(x,n)+x**(n+1)/factorial(n+1)/(1-x/(n+2))

# Least fixed point bounds for the tree return series.
x=Q(1,2)
z=x/4
l=x*x/8
C=Q(1094,1000)
assert 1+5*z*z*C*C<=C
D=2*(1/(1-6*z*z*C)-1)
s=Q(132293,10**6)
assert z+Q(10,3)*z*s*s<=s
r=1-l*(5-2*D)/3/(1+6*l)
r4=1-l*(Q(17,3)-2*D)/3/(1+6*l)
y=Q(127023,10**6)
y4=Q(12625,10**5)
assert r*s<=y and r4*s<=y4
print("tree",*[float(a) for a in (D,r,r4,y,y4)])

# Local average for a single plaquette
mu=x*x*(4+12*x*x)/16
h=Q(1,6)
term=(Q(1,6)-Q(4,30)+(Q(2,6)-Q(2,30))*3*mu
    +Q(3,24)*(1+3*h*h)+(Q(2,24)-Q(2,30))*3*mu+Q(3,4)*h*mu)
g=Q(271,1000)
p=Q(375,1000)
p1=Q(305,1000)
assert (1+x*x*term)/4<=g
assert (1+3*h*h)/4<=g
assert (1+3*h)/4<=p and (1+2*mu)/4<=p1

def seq(a,n):
    x0,x1=2,a
    for j in range(2,n+1):
        x0,x1=x1,a*x1-5*x0
    return x1
def B(n):
    return sum(m*seq(v,n) for v,m in zip([-6,-4,-2,0,2,4,6],[1,6,15,20,15,6,1]))+256
assert [B(j) for j in (4,6,8,10)]==[1920,30720,762240,19415040]
N=42
R=sum(Q(2*B(j),j)*y**j for j in range(4,N+1,2))
R+=Q(768,N+2)*(5*y)**(N+2)/(1-(5*y)**2)
a=960*y**4
b=10240*y**6
c=(190560-480)*y**8
d=3883008*y**10
deduction=(a-g*960*y4**4)+(1-g)*b
deduction+=(1-p1)*(c+d+a*b+Q(99,100)*b*b/2+Q(99,100)*a**3/6+Q(95,100)*a*c+Q(94,100)*a*d)
deduction+=(1-p*p1)*Q(239,240)*a*a/2
bound=exp_upper(R)-deduction
print("R, deduction, ratio, exp(.095)",*[float(v) for v in (R,deduction,bound,exp_lower(Q(95,1000)))])
assert bound<exp_lower(Q(95,1000))

print("verified")
