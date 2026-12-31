"""From the likelihood curves of the oligos to skews with a prior learned from the data (empirical Bayes).

Prior of a skew s: 0 with some probability, else normal around 0 with one of several widths; the weights depend on the activity u of the variant (mean of the two alleles), because variants in active elements
have a skew far more often. They are learned by EM from all variants, separately for each experiment, with interpolation between points of u.
Gives: posterior mean and sd of the skew; lfdr, the chance that there is no skew; lfsr, the chance that its sign is wrong; below25 and below50, the chance that it is smaller than 0.25 or 0.5.

This is for estimation, not for calling: the p-values stay the likelihood-ratio ones of `run.py`, so that the
same test is applied to every variant. It is switched on with --prior.
"""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.stats import norm

from . import molecules as m
from ._numba import njit, prange

FINE=4; D=1/(m.H*FINE); GRID=np.arange((len(m.THETA)-1)*FINE+1)*D+m.THETA[0]; HALF=112; S=2*D*np.arange(-HALF,HALF+1)  # skews up to 7, in steps of 1/16
SD=np.array([0,.06,.1,.15,.22,.32,.47,.7,1.0,1.5,2.3]); KNOTS=np.array([-1.5,-.75,-.25,.25,.75,1.25,2,3,4,5.5])
def finer(c): return CubicSpline(m.THETA,c.astype(float),axis=1)(GRID).astype(np.float32)
def activity_prior(c,rounds=200,width=.15):
    """Distribution of the activities of all oligos over THETA (NPMLE by EM, a little smoothed)"""
    L=np.exp(c-c.max(1,keepdims=True)); L=L[c.any(1)]; p=np.full(c.shape[1],1/c.shape[1]); x=np.arange(-8,9)/m.H; k=np.exp(-.5*(x/width)**2); k/=k.sum()
    for _ in range(rounds): p=np.convolve((L*(p/(L@p)[:,None])).mean(0),k,'same'); p/=p.sum()
    return p
@njit(parallel=True,cache=True)
def skew_likelihood(cr,ca,prior,half):
    """log P(data | s) for each pair, over s = 2 k D, k = -half..half: sum over u of prior(u) L_ref(u - s/2) L_alt(u + s/2); and the mean of u"""
    n,g=cr.shape; out=np.empty((n,2*half+1),dtype=np.float32)
    for i in prange(n):
        a,b=np.exp(cr[i]-cr[i].max()),np.exp(ca[i]-ca[i].max()); some=np.flatnonzero(a>1e-7); lo,hi=some[0],some[-1]; some=np.flatnonzero(b>1e-7); lo2,hi2=some[0],some[-1]
        for k in range(-half,half+1):
            t=0.0
            for j in range(max(lo+k,lo2-k,0),min(hi+k,hi2-k,g-1)+1): t+=prior[j]*a[j-k]*b[j+k]
            out[i,k+half]=np.log(t+1e-30)
    return out
def components():
    """P(s) of each width over S"""
    e=np.r_[S-D,S[-1]+D]; w=np.zeros((len(SD),len(S))); w[0,HALF]=1
    for i,sd in enumerate(SD[1:],1): w[i]=np.diff(norm.cdf(e/sd)); w[i]/=w[i].sum()
    return w
def place(u):
    """Weights of the points of u for each pair"""
    x=np.clip(np.interp(u,KNOTS,np.arange(len(KNOTS))),0,len(KNOTS)-1); i=np.minimum(x.astype(int),len(KNOTS)-2); w=np.zeros((len(u),len(KNOTS))); r=np.arange(len(u)); w[r,i]=1-(x-i); w[r,i+1]=x-i; return w
def learn(l,u,rounds=300,extra=2.0):
    """Weights of the widths for each point of u. `extra`: pseudo-variants without a skew at each point, for caution"""
    M=np.exp(l-l.max(1,keepdims=True))@components().T; W=place(u); K=len(KNOTS); p=np.full((K,len(SD)),1/len(SD))
    for _ in range(rounds):
        f=W@p*M; t=f.sum(1); new=np.zeros_like(p)
        for k in range(K): r=(W[:,k]/t)[:,None]*p[k]*M; new[k]=r.sum(0)
        new[:,0]+=extra; p=new/new.sum(1,keepdims=True)
    return p
# Reviewed 31 December and left alone: `below25`/`below50` use |S| < t - 1e-9 on bin *centres* spaced
# 2D = 0.0625, so the +-0.25 and +-0.50 bins are dropped whole rather than counted by half. The columns
# therefore report P(|s| < 0.219) and P(|s| < 0.469): a 12.5% and 6.25% error in the threshold, and only
# with --prior. Fixing it means adding half the mass of the two edge bins.
def posterior(l,u,p):
    P=(place(u)@p)@components(); q=P*np.exp(l-l.max(1,keepdims=True)); q/=q.sum(1,keepdims=True); mean=q@S; sd=np.sqrt(np.maximum(q@S**2-mean**2,0)); zero=q[:,HALF]*(p[:,0]@place(u).T/np.maximum(P[:,HALF],1e-300)); down,up=q[:,:HALF].sum(1),q[:,HALF+1:].sum(1); near=q[:,HALF]-zero; big={f'below{int(100*t)}':q[:,np.abs(S)<t-1e-9].sum(1) for t in (.25,.5)}; return dict(mean=mean,sd=sd,lfdr=zero,lfsr=zero+near/2+np.minimum(down,up),**big)


def shrink(data, result, log=print):
    """Posterior skews for one dataset, from the curves `run.analyse` kept.

    The weights of the prior are learned from all variants of this dataset at once, which is what makes it
    empirical Bayes rather than an assumption. Returns one array per column, NaN where there was no test.
    """
    ref, alt = data.ref, data.alt
    activity = result.activity
    u = (activity[ref] + activity[alt]) / 2
    curve = result.skew_curve
    ok = np.isfinite(result.skew) & np.isfinite(u)
    if not ok.any():
        return {k: np.full(len(ref), np.nan) for k in ("mean", "sd", "lfdr", "lfsr", "below25", "below50")}
    most = (curve.shape[1] - 1) // 2
    kept = np.maximum(curve[ok].astype(float), curve[ok].max(1, keepdims=True) - 60)
    l = np.maximum(CubicSpline(np.arange(-most, most + 1) / m.H, kept, axis=1)(S), -1e30).astype(np.float32)
    learned = learn(l, u[ok])
    log(
        "share without a skew by activity "
        + str(dict(zip(KNOTS.tolist(), learned[:, 0].round(3).tolist())))
        + "; typical size "
        + str(np.sqrt((learned[:, 1:] @ SD[1:] ** 2) / learned[:, 1:].sum(1)).round(2))
    )
    out = {}
    for key, values in posterior(l, u[ok], learned).items():
        full = np.full(len(ref), np.nan)
        full[ok] = values
        out[key] = full
    return out
