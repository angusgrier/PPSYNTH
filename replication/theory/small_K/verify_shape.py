"""Direct endpoint comparisons: pointwise shape and separate weights.

Python 3.10+; no packages required. Run with: python3 verify_shape.py
No sampling or floating point comparison. All assertions are rational, with
outward rounding for exponentials. The printed upper percentages are on
the full limiting mean prediction scale, including the shared error.

The setting of Appendix C.4: fixed positive weights in the limit, g=1,
the 10 penalties in Section 2 and the original score rule eta=1/(2 Lbar).
The dimension pairs (J,K) are not empirical claims about any application.

Notation: p=(J-1)(K-1), c=p/(2K), b=2/K, t=X/p, X~chi-square(p,p*r)
(noncentrality p*r). For u=lambda/(1+lambda), scores f=t*u^2-2u,
pi proportional to exp(-c*f), h_j=E_pi[u^j], q=h_1, k=h_3-q*h_2.
The limiting adjusted risk difference from separate weights is E_r[L(t)]
with L=t*(q^2+b*k)-2q. The difference from common weights is E_r[H(t)]
with H(t)=2+L(t)-t.

The interval checks prove (i) L lies below a global constant, (ii) L
lies below a polynomial whose expectation is strictly negative on a
specified interval of r, (iii) L lies below a line giving an explicit
improvement for r<=2, and (iv) several bounds for L' used to compare
with common weights. An analytic bound covers t>=80000.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled (no -O or PYTHONOPTIMIZE).")

from fractions import Fraction as F
from functools import lru_cache

if not __debug__:
    raise RuntimeError('Run without -O, since verification uses assertions.')

A = F(80000)
GRID = tuple(map(F, ("0", ".01", ".03", ".1", ".3", "1", "3", "10", "30")))
U = tuple(v/(1+v) for v in GRID) + (F(1),)
POWERS = tuple(tuple(u**j for u in U) for j in range(1,6))
SCALE = 2**120
# (J,K): cap L, upper r for separate, m, B for the line L<m*(t-3)-B,
# and the step upper bounds on L' starting at the listed cut points.
CASES = {
    (9,2):   (".0374",80, ".05",".10",
              [(0,"1.03"),(".6",".96"),("1.25",".72")]),
    (20,2):  (".0125",175,".08",".14",
              [(0,"1"),(1,".94"),("1.25",".83")]),
    (20,3):  (".00825",200,".10",".195",
              [(0,"1"),(1,".91"),("1.25",".78"),("1.4",".65")])
}


def exp_bounds(x):
    """Return integers enclosing SCALE*exp(-x)."""
    y=x/2**40
    assert 0 <= y <= 1
    # 1-y <= exp(-y) <= 1/(1+y); then square forty times.
    lo=(SCALE*(1-y))//1
    hi=-((-SCALE/(1+y))//1)
    for _ in range(40):
        lo=lo*lo//SCALE
        hi=-((-hi*hi)//SCALE)
    return lo,hi


def bound_poly(j,k,left,right):
    """Lower bound the pointwise majorant on a closed interval."""
    if j==9:
        # Center u at t=81. Bound u^2 above and u^4 below.
        x,y=left-81,right-81
        mn=0 if x<=0<=y else min(x*x,y*y)
        return (44000+522000*x-2000*max(x*x,y*y)+mn**2)/2000000000
    if k==2:
        return F(".000081")*(left-176)
    return F(".0000556")*(left-201)


def expected_poly(j,k,rstop):
    """Show E[majorant] <= 0 on 0 <= r <= rstop."""
    if j==20:
        # E_r[t]=1+r and both lines have positive slope.
        assert bound_poly(j,k,0,0)<bound_poly(j,k,1+rstop,1+rstop)==0
        return
    # For p=8, t=X/p with X noncentral chi-square(p,p*r), the variance,
    # third central moment and fourth cumulant are v, w and z.
    assert (j,k,rstop)==(9,2,80)
    p=8
    def expectation(d):
        r=80-d
        v=F(2,p)*(1+2*r)
        w=F(8,p**2)*(1+3*r)
        z=F(48,p**3)*(1+4*r)
        # t-81 has mean -d.
        m2=d*d+v
        m4=d**4+6*d*d*v-4*d*w+3*v*v+z
        return 44000-522000*d-2000*m2+m4
    def power_form(d):
        return d**4-3*d**3-F(7025,4)*d**2-F(4169933,8)*d-F(1011511,32)
    # Equality at 5 distinct points proves the polynomial identity.
    assert all(expectation(F(i))==power_form(F(i)) for i in range(5))
    # 0<=d<=80 implies d^4<=80^3*d. All remaining coefficients are negative.
    assert 80**3<F(4169933,8) and power_form(0)<0


def verify(j,k):
    p=(j-1)*(k-1)
    c=F(p,2*k)
    b=F(2,k)
    C,rstop,M,intercept,cuts=CASES[j,k]
    cap,m,B=F(C),F(M),F(intercept)
    cuts=[(F(left),F(ceiling)) for left,ceiling in cuts]

    @lru_cache(None)
    def endpoints(t):
        f=[t*u*u-2*u for u in U]
        m=min(f)
        lo,hi=zip(*(exp_bounds(c*(v-m)) for v in f))
        def vec(w,den):
            return tuple(sum(a*v for a,v in zip(power,w))/sum(den)
                         for power in POWERS)
        return vec(lo,hi),vec(hi,lo)

    # h_j'=-c Cov_pi(u^j,u^2)<=0. Hence all 5 moments lie between
    # lower endpoint bounds at right and upper bounds at left.
    # q'=-c*kappa; kappa'=-c*tau where
    # tau=h5-2*h2*h3-q*h4+2*q*h2^2.
    # L'=q^2+(2c+b)*kappa-2ctq*kappa-bct*tau.
    def certify(lo,hi,ceiling):
        pending=[(lo,hi)]
        count=0
        while pending:
            x,y=pending.pop()
            a1,a2,a3,a4,a5=endpoints(y)[0]
            z1,z2,z3,z4,z5=endpoints(x)[1]
            kmin=max(F(0),a3-z1*z2)
            kmax=z3-a1*a2
            tmin=a5-2*z2*z3-z1*z4+2*a1*a2*a2
            Lmax=y*(z1*z1+b*kmax)-2*a1
            Dmax=z1*z1+(2*c+b)*kmax-2*c*x*a1*kmin-b*c*min(x*tmin,y*tmin)
            if Dmax<ceiling and Lmax<min(cap,bound_poly(j,k,x,y),m*(x-3)-B):
                count+=1
                continue
            if y-x<F(1,10**12):
                raise ArithmeticError("Failed to certify",x,y)
            mid=(x+y)/2
            pending.extend([(x,mid),(mid,y)])
        print(f'  [{lo},{hi}]: L\' < {ceiling}; {count} closed intervals')

    for i,(start,ceiling) in enumerate(cuts):
        end=cuts[i+1][0] if i+1<len(cuts) else A
        certify(start,end,ceiling)

    # The denominator of pi is >=1. For u>0, t*u^2*exp(-c*f(t,u))
    # is decreasing on t>=A; sum at A therefore bounds t*h2.
    assert A*U[1]>2 and c*A*U[1]**2>1
    th2=A*sum(u*u*exp_bounds(c*(A*u*u-2*u))[1] for u in U[1:])/SCALE
    # q^2 <= h2, 0<=kappa<=h2. Also
    # |tau|=|E_pi[(u-q)(u^2-h2)^2]|<=Var_pi(u^2)<=h2.
    assert (1+b)*th2<cap
    assert ((1+2*c+b)/A+b*c)*th2<cuts[-1][1]
    if j==9:
        # For t>=A, (t-81)^4-2000(t-81)^2 is increasing.
        assert (A-81)**2>2000
    assert cap<bound_poly(j,k,A,A)
    assert m>0 and cap<m*(A-3)-B
    # Therefore E_r L < m*(r-2)-B <= -B whenever r<=2.
    expected_poly(j,k,rstop)
    print(f'  [{A}, infinity): verified.')
    print(f'  D(r)-1 < {cap} for all r; D(r)<1 for 0<=r<={rstop}.')
    print(f'  L(t)<{m}*(t-3)-{B} globally, so D(r)<1-{B} on 0<=r<=2.')
    loss=100*cap*(k-1)/k
    print(f'  Loss vs separate (including average): < {float(loss):g}%.')
    # For Y~chi-square(p+2,p*r), Poisson differentiation followed
    # by gamma integration by parts gives D'(r)=E_r L'(Y/p).
    # Y is stochastically increasing in r. At r>=r0, use Cantelli
    # at r0 to bound P(Y/p>=s) from below at every positive cut s.
    # This does not require us to assume L' is decreasing.
    def derivative_lower(r0):
        mean=1+r0+F(2,p)
        var=2*(p+2+2*p*r0)/p**2
        bound=1-cuts[0][1]
        for i in range(1,len(cuts)):
            s,curr=cuts[i]
            drop=cuts[i-1][1]-curr
            delta=max(F(0),mean-s)
            assert drop>0
            bound+=drop*delta**2/(delta**2+var)
        return bound
    # For every r, D(r)-r decreases. When J=20 this follows directly
    # from L'<1. When J=9, L'>1 is possible but averaging resolves it.
    assert derivative_lower(F(0))>0
    # For .5<=r<=1, d(r-D)/dr > g, so that verifying
    # .5-D(.5)>g*(.5+1/(K-1)) suffices for gain g over the entire
    # interval. The one-point calculation is separate from this script.
    g=B*(k-1)/k
    lb=derivative_lower(F(1,2))
    assert lb>g
    print(f'  (r-D) increases globally; for r>=1/2 its derivative')
    print(f'  exceeds {lb} (about {float(lb):.6f}), greater than {g}.')
    endpoints.cache_clear()


if __name__=="__main__":
    for J,K in CASES:
        print(f'J={J}, K={K}',flush=True)
        verify(J,K)

