"""Numerical checks for the direct comparison in Meet Me in the Middle.

Run: python3 compare_risks.py   (requires numpy and scipy).
This script changes no files.  Save stdout to a text file if desired.

The ten grid points, equal curvature g=1, and averaging constant 1/2 are
unchanged.  The four rows of Table C.2 vary the numbers J of donors and K of outcomes.
The first uses the dimensions of the Quebec application, not its data.

For each fixed r, put p=(J-1)(K-1), X~noncentral chi squared(p, p*r).
Conditional on X=x, q is the weighted average of the fractions pooled u,
and c is the weighted covariance of u and u^2.  The adjusted limiting risks
for common and separate weights are r and 1.  Two independent identities
from Online Appendix C.4 give the excess over separate weights:

  D(r)-1 = E[(X/p)*(q^2+2c/K) - 2q]
         = E[(X/p)*(q^2-2q)] + 2r E[q(Y)],

where Y has two additional degrees of freedom and the same noncentrality.
Keep the excess instead of adding and subtracting 1 to avoid cancellation.
For percentage comparisons add 1/(K-1) to all three adjusted risks.  The
quantities are leading terms for expected squared errors in untreated means,
not RMSE for average treatment effects.

All calculations are numerical illustrations, not interval certificates.
The scan may miss crossings or extrema.  It is used to identify candidate
intervals and refine local extrema, not to draw any conclusion about all r.
"""
import numpy as np
from scipy.stats import ncx2
from scipy.optimize import brentq, minimize_scalar
from scipy.special import roots_legendre

U = 1 - 1/(1+np.array([0,.01,.03,.1,.3,1.,3.,10.,30.,np.inf]))

class Model:
    def __init__(self, J, K):
        self.p, self.K, self.base = (J-1)*(K-1), K, 1/(K-1)
        self.z, self.w = roots_legendre(180)
        self.z2, self.w2 = roots_legendre(224)

    def diff(self, r, direct=False):
        # Integrate over radius sqrt(X) using two truncation ranges and
        # different Gauss-Legendre nodes.  The density needs Jacobian 2r.
        p, k = self.p, self.K
        z, w, half = (self.z2, self.w2, 18) if direct else (self.z, self.w, 16)
        nc = p*np.atleast_1d(r).astype(float)[:,None]
        center = np.sqrt(p + nc)
        lo = np.maximum(0.,center-half)
        span = .5*(center+half-lo)
        rad = lo + span*(z+1)
        x = rad*rad
        b = np.exp((p*U - .5*x[...,None]*U**2)/k)
        pi = b/b.sum(axis=2,keepdims=True)
        q = pi@U
        pdf = ncx2.pdf(x,p,nc)
        if not direct:
            cov = pi@U**3 - q*(pi@U**2)
            expr = (x/p*(q*q+2*cov/k)-2*q)*pdf
        else:
            expr = (x/p*(q*q-2*q)*pdf
                    + 2*(nc/p)*q*ncx2.pdf(x,p+2,nc))
        answer = ((w*2*rad*span)*expr).sum(axis=1)
        return answer.item() if np.ndim(r)==0 else answer

    def gain(self,r,direct=False):
        return -100*(self.diff(r,direct)+np.maximum(0.,1-r))/(self.base+np.minimum(r,1))


def extrema_on_mesh(f, grid, values, maximize=False):
    """Refine sampled local extrema and compare both endpoints."""
    sign = -1 if maximize else 1
    scores = sign*values
    cuts = np.where((scores[1:-1] <= scores[:-2])
                    & (scores[1:-1] < scores[2:]))[0]+1
    candidates = [(scores[i],grid[i]) for i in (0,-1)]
    for i in cuts:
        result = minimize_scalar(lambda r:sign*f(r),
                                 bounds=(grid[i-1],grid[i+1]),
                                 method="bounded",
                                 options={"xatol":1.e-11})
        if not result.success:
            raise ArithmeticError("Extremum search failed")
        candidates.append((result.fun,result.x))
    value,r = min(candidates)
    return r,sign*value


def compare(J,K):
    model = Model(J,K)
    print(f"Donors J={J}, outcomes K={K}, p={model.p}, "
          f"common term = {model.base:g}")
    # Scan on linear and geometric grids.  The .5 to 2 segment is part
    # of the linear grid. Scanning large r is for additional crossings.
    rs = np.r_[np.linspace(0,2,201),np.geomspace(2,50000,501)[1:],
               np.geomspace(50000,400000,14)[1:]]
    delta = model.diff(rs)
    gains = -100*(delta+np.maximum(0.,1-rs))/(model.base+np.minimum(rs,1))
    cuts = np.where(gains[:-1]*gains[1:]<0)[0]
    roots = []
    for i in cuts:
        left,right = rs[i],rs[i+1]
        pair = [brentq(lambda r:model.gain(r,direct),left,right,xtol=1e-12)
                for direct in (False,True)]
        if abs(pair[0]-pair[1]) > 1e-8*max(1,pair[0]):
            raise ArithmeticError("Crossing estimates disagree")
        print("  Crossing, two calculations:    %15.8f %15.8f" % tuple(pair))
        roots.append(pair[0])
    print("  Intervals of gains seen in the scan:")
    if len(roots)%2 or gains[0] >= 0 or gains[-1] >= 0:
        raise ArithmeticError("Inspect signs and brackets")
    extra = []
    for lo,hi in zip(roots[::2],roots[1::2]):
        print(f"    ({lo:.8f}, {hi:.8f})")
        if lo > 1:
            loc = (rs>=lo)&(rs<=hi)
            x,y = extrema_on_mesh(model.gain,rs[loc],gains[loc],maximize=True)
            print(f"      largest remote gain found: {y:.8f}% near r={x:.6f}")
            extra.append(x)
    # Greatest excess over each endpoint in the adjusted risk units.
    pos_sep,sep = extrema_on_mesh(model.diff,rs,delta,maximize=True)
    pos_com,com = extrema_on_mesh(lambda r:model.diff(r)+1-r,
                                  rs,delta+1-rs,maximize=True)
    print(f"  Largest D(r)-1 found: {sep:.10f} near r={pos_sep:.5f}, "
          f"loss {100*sep/(1+model.base):.6f}% vs separate")
    print(f"  Largest D(r)-r found: {com:.10f} near r={pos_com:g}, "
          f"loss {100*com/(pos_com+model.base):.6f}% vs common")
    region = (rs>=.5)&(rs<=2)
    x,y = extrema_on_mesh(model.gain,rs[region],gains[region])
    print(f"  Least gain found on [.5,2]: {y:.6f}% at r={x:g}")
    check = np.r_[0,.5,1,2,4,10,16,80,100,175,200]
    print("           r         D(r)     Gain vs better (%)")
    for r,d,g in zip(check,model.diff(check),model.gain(check)):
        print(f"    {r:8.3f}   {1+d:10.7f}     {g:12.6f}")
    # Check all printed locations plus the complete interval [.5,2] mesh.
    probes = np.r_[roots,extra,rs[region],x,pos_sep,pos_com,check]
    err = max(abs(model.diff(probes)-model.diff(probes,True)))
    print(f"  Largest absolute discrepancy in D at check points: {err:.3g}\n")
    if err > 1e-10:
        raise ArithmeticError("Cross-check failed")


if __name__ == "__main__":
    for j,k in [(9,2),(20,2),(20,3),(20,4)]:
        compare(j,k)

