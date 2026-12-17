"""Certify D(0), D(r_low), D(1/2), D(1) for the direct comparison.
Use Python >=3.10, no -O. Requires only verify_shape.py in this folder.
All decisions use integers, not floating point. See Appendix C.6 for the
derivation of the quadrature bound; these are not extrapolated point values.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled (no -O or PYTHONOPTIMIZE).")

from fractions import Fraction as F
from functools import lru_cache
from verify_shape import CASES, U
S=2**600
def exp_bounds(x):
    # Enclose S*exp(-x) via (1-y)<=exp(-y)<=1/(1+y), square 40 times.
    y=x/2**40
    assert 0<=y<=1
    l,h=(S*(1-y))//1,-((-S/(1+y))//1)
    for _ in range(40):
        l,h=l*l//S,-((-h*h)//S)
    return l,h

# Grid z=sqrt(t) from 0 to 4. Each panel has 8 steps, halfwidth 1/768.
# The complex disk of radius 1/64 has radius 12 times this halfwidth.
N = 3072
R = N//64
assert 64*R == N and R == 12*4
WEIGHTS=(989,5888,-928,10496,-4540,10496,-928,5888,989)
DEN=sum(WEIGHTS)
assert DEN==28350 and sum(map(abs,WEIGHTS)) < 2*DEN
for j in range(10):  # exact through degree 9 on [0,8]
    assert sum(w*i**j for i,w in enumerate(WEIGHTS))*(j+1)==DEN*8**j
# For |z-m|<=1/64, 0<=m<=4, c=p/(2K) <= 19/3,
# c |Im(z^2)| <= (19/3)(8+1/64)/64 < 1; cos(x)>=1-x^2/2.
# Thus |h_i|<=2 there; |z^2|<17, |L(z^2)|<=174.
# |W(z)| <= exp[p(2mR+R^2)] W(m+R) < 150 W(m+R), R here = 1/64.
assert F(19,3)*(8+F(1,64))/64 < 1 and (4+F(1,64))**2 < 17
assert 38*(8+F(1,64))/64 < 5 and 150*exp_bounds(F(5))[0] > S
# Weighted error in panel average: Taylor through degree 9,
# tail bound times (1+sum |weights|/DEN), strictly less than
# err * W(m+R). Integrate L and W separately (no target shift).
ERR=3*175*150*F(12,11)/12**10
SERIES=135
def up(a,b):
    return -(-a//b)

def verify(j,k):
    p=(j-1)*(k-1)
    assert p<=38 and F(p,2*k)<=F(19,3) and p>=8 and k>=2
    low,gain,atone,loss={
        (9,2):(".35",".05",".19",".135"),
        (20,2):(".21",".07",".20",".043"),
        (20,3):(".12",".13",".29",".043")
    }[j,k]
    low,gain,atone,loss=map(F,(low,gain,atone,loss))
    base=F(1,k-1)
    assert F(CASES[j,k][3]) == gain*(base+1)
    # p(u^2*t-2u)/(2K) + p/K is nonnegative.
    # The common shift avoids positive exponentials.
    uv=[(u.numerator,u.denominator) for u in U]
    @lru_cache(None)
    def L(i):
        nl=nh=0
        lo=[0,0,0]; hi=[0,0,0]
        for a,b in uv:
            e=F(p*((2*b*b-2*a*b)*N*N+i*i*a*a),2*k*b*b*N*N)
            l,h=exp_bounds(e)
            nl+=l; nh+=h
            for d in range(1,4):
                lo[d-1]+=l*a**d//b**d
                hi[d-1]+=up(h*a**d,b**d)
        assert nl>0
        q,y,z=[v*S//nh for v in lo]
        Q,Y,Z=[up(v*S,nl) for v in hi]
        return (i*i*(k*q*q+2*(z*S-Q*Y))//(k*S*N*N)-2*Q,
                up(i*i*(k*Q*Q+2*(Z*S-q*y)),k*S*N*N)-2*q)

    @lru_cache(None)
    def base_weight(i):
        # z^(p-1) exp(-p z^2/2) in units of S.
        el,eh=exp_bounds(F(p*i*i,2*N*N))
        return (el*i**(p-1)//N**(p-1),up(eh*i**(p-1),N**(p-1)))

    def integrate(r):
        assert 0<=r<=1
        @lru_cache(None)
        def weight(i):
            # Positive Poisson mixture, stripped of z-independent constants.
            # Terms beyond SERIES are bounded by the last term.
            lo,hi=base_weight(i)
            if r==0:return lo,hi
            a=p*p*i*i*r.numerator
            b=2*N*N*r.denominator
            ql=qh=sl=sh=S
            for h in range(1,SERIES+1):
                f=b*h*(p+2*h-2)
                ql=ql*a//f
                qh=up(qh*a,f)
                sl+=ql; sh+=qh
                if qh<=1 and 2*a<=f:break
            assert 2*a<=b*(h+1)*(p+2*h)
            return lo*sl//S,up(hi*(sh+qh),S)
        @lru_cache(None)
        def values(i):
            l,h=weight(i); x,y=L(i)
            return l,h,min(x*l,x*h)//S,up(max(y*l,y*h),S)
        al=ah=bl=bh=total_error=0
        for left in range(0,4*N,8):
            for i,w in enumerate(WEIGHTS,left):
                l,h,x,y=values(i)
                if w<0:l,h,x,y=h,l,y,x
                al+=w*l; ah+=w*h; bl+=w*x; bh+=w*y
            total_error+=weight(left+4+R)[1]
        # Width times 1/DEN gives the integrals in S units.
        err=F(8,N)*ERR*total_error
        # For t>=16, log[W(sqrt(t))/(2sqrt(t))]' <= -p/4.
        # Indeed the mixture index m conditional on t satisfies
        # E[m(m+p/2-1)]=p^2 r t/4, so E[m]<=p sqrt(rt)/2, and
        # (p/2-1)/t - p/2 + E[m]/t <= p/32 - p/2 + p/8 < -p/4.
        # Integral W over z>=4 thus <= W(4)/(2p). -2<=L<1 by
        # q in [0,1], kappa>=0, and the global cap proved in verify_shape.
        tail=F(weight(4*N)[1],2*p)
        a0=F(8*al,DEN*N)-err
        a1=F(8*ah,DEN*N)+err+tail
        b0=F(8*bl,DEN*N)-err-2*tail
        b1=F(8*bh,DEN*N)+err+tail
        assert a1>=a0>0 and b0<=b1
        vals=[1+b/a for a in (a0,a1) for b in (b0,b1)]
        lower,upper=min(vals),max(vals)
        weight.cache_clear();values.cache_clear()
        return lower,upper
    print(f"J={j}, K={k}, p={p}",flush=True)
    for r,target in [(F(0),loss*base),(low,low),(F(1,2),F(1,2)-gain*(base+F(1,2))),(F(1),1-atone*(1+base))]:
        lo,hi=integrate(r)
        fmt=lambda n:f'{n//10**8}.{n%10**8:08d}'
        print(f"  r={str(r):>5s}: {fmt((lo*10**8).__floor__())} <= D <= {fmt((hi*10**8).__ceil__())} ; target D < {target}",flush=True)
        assert hi<target
    print("  All four anchor inequalities verified.",flush=True)
    base_weight.cache_clear();L.cache_clear()

if __name__=="__main__":
    for j,k in CASES:verify(j,k)

