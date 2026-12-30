"""Skew of a variant from the barcodes of both alleles together, with what the pool tells: barcodes of the two alleles are about equally abundant.

The likelihood of molecules.py for each allele is kept over its activity AND the abundance of its barcodes. The two abundances have a joint prior: normal with the spread of the library, and a difference that is a
mixture of normals of several widths, learned from the plasmid counts of all variants (EM). Typically the difference is 0.06 to 0.15 log2, while the plasmid counts of an allele say it only to 0.1 to 0.3. Ratios of
RNA and DNA carry that noise into the skew; here it is weighed against what is known."""
from __future__ import annotations

import numpy as np

from . import molecules as m
from ._numba import njit, prange

TAU=np.array([.02,.05,.08,.12,.18,.27,.4,.6,1.0])  # widths of the difference of the abundances (log2)


def tables(dna_fit, rna_fit, dna, rna, oligo, n, block=2_000_000, points=17, width=3.0, kind=None):
    """log L of each oligo over the abundance of its barcodes (`points` values around what the DNA says) and THETA; and these abundances (log2). `oligo` is sorted. `kind`: class of each barcode. Also mean and error of the abundance from the DNA alone."""
    kind=np.zeros(len(dna),np.int64) if kind is None else kind.astype(np.int64); keep=dna.any(axis=1)|rna.any(axis=1); dna,rna,oligo,kind=dna[keep],rna[keep],oligo[keep],kind[keep]; prior=np.atleast_2d(dna_fit.prior); share=np.atleast_1d(np.asarray(rna_fit.share,float)); share=np.full(len(prior),share[0]) if len(share)==1 else share; rows=np.ascontiguousarray(rna_fit.tables().transpose(0,2,1)); y=m.bin_of(rna); dt,d,some=dna_fit.tables(),m.bin_of(dna),dna.any(axis=1); s=m.starts(oligo,n)
    no_dna,no_rna=np.exp(-(2.0**m.LAM)*dna_fit.rate.sum()),np.exp(-(2.0**m.Rna.rates())*rna_fit.rate.sum()); spread,reach=dna_fit.spread*m.H/m.STEP,round(3*m.H/m.STEP); out=np.zeros((n,points,len(m.THETA)),np.float32); top,error=np.zeros(n),np.full(n,spread); first=0
    while first<n:
        last=max(first+1,int(np.searchsorted(s,s[first]+block,side='right'))-1); a,b=s[first],s[last]
        if b>a:
            begin=s[first:last+1]-a; like,_=m._dna_likelihood(dt,d[a:b]); has=some[a:b]; t,e=m._range(like[has],kind[a:b][has],np.r_[0,np.cumsum(has)][begin],prior,dna_fit.seen(),spread,reach); top[first:last],error[first:last]=t,e
            m._joint(rows,y[a:b],like,kind[a:b],begin,prior,no_dna,no_rna,t,e,spread,points,width,m.on_every_point(rna_fit.effect),rna_fit.dead,rna_fit.wrong,share,m.STEP,out[first:last])
        first=last
    unit=m.STEP/m.H; x=(top[:,None]+error[:,None]*width*np.linspace(-1,1,points))*unit; return out,x,top*unit,error*unit,np.diff(s)>0


def single(T,x,spread):
    """Curve over THETA of each oligo alone: the abundance is integrated out with the prior of the library."""
    w=np.ones(T.shape[1]); w[0]=w[-1]=.5; out=np.empty((len(T),T.shape[2]))
    for a in range(0,len(T),20000): t=T[a:a+20000].astype(float)+(np.log(w)-.5*(x[a:a+20000]/spread)**2)[:,:,None]; top=t.max((1,2),keepdims=True); out[a:a+20000]=np.log(np.exp(t-top).sum(1)+1e-300)
    return out


def difference(top,error,ref,alt,spread,rounds=300):
    """Weights of the widths TAU of the difference of the abundances of two alleles, from the plasmid counts alone. `top` and `error` hold the prior of the library, a normal distribution with this `spread`; it is
    taken off first, because it pulls both alleles towards the mean, and the difference would look too small."""
    f=1-(error/spread)**2; f=np.where(f>.2,f,np.nan); x,v=top/f,error**2/f; d,v=x[alt]-x[ref],v[ref]+v[alt]; ok=np.isfinite(d)&(v<.72); d,v=d[ok],v[ok]; d=d-np.median(d); L=np.stack([np.exp(-.5*d**2/(v+t*t))/np.sqrt(v+t*t) for t in TAU],1); w=np.full(len(TAU),1/len(TAU))
    for _ in range(rounds): r=L*w; w=(r/r.sum(1,keepdims=True)).mean(0)
    return w


@njit(parallel=True,cache=True,fastmath=True)
def _pairs(Tr,Ta,xr,xa,ref,alt,spread,tau,weight,activity,most):
    """For each pair: the best skew and its error; twice the log of the likelihood ratio against no skew; and log L of the skew, over the points of THETA apart (-most..most), with the activity integrated out with the
    prior `activity`"""
    n,points,nt=len(ref),xr.shape[1],Tr.shape[2]; best,error,ratio=np.empty(n),np.empty(n),np.empty(n); out=np.empty((n,2*most+1),dtype=np.float32)
    for p in prange(n):
        r,a=ref[p],alt[p]; A,B=np.empty((points,nt)),np.empty((points,nt)); ma,mb=-1e300,-1e300
        for i in range(points):
            for t in range(nt): ma=max(ma,Tr[r,i,t]); mb=max(mb,Ta[a,i,t])
        for i in range(points):
            e=0.5 if i==0 or i==points-1 else 1.0
            for t in range(nt): A[i,t]=e*np.exp(Tr[r,i,t]-ma); B[i,t]=e*np.exp(Ta[a,i,t]-mb)
        W=np.empty((points,points))
        for i in range(points):
            for j in range(points):
                u,d,v=(xr[r,i]+xa[a,j])/2,xa[a,j]-xr[r,i],0.0
                for k in range(tau.shape[0]): v+=weight[k]/tau[k]*np.exp(-.5*(d/tau[k])**2)
                W[i,j]=np.exp(-.5*(u/spread)**2)*(v+1e-12)
        M=np.dot(A.T,np.dot(W,B)); top=0.0; x=y=1
        for i in range(1,nt-1):
            for j in range(1,nt-1):
                if M[i,j]>top: top=M[i,j]; x=i; y=j
        # a quadratic through the nine points around the summit of log M
        g=np.empty((3,3))
        for i in range(3):
            for j in range(3): g[i,j]=np.log(M[x+i-1,y+j-1]+1e-300)
        fx,fy=(g[2,1]-g[0,1])/2,(g[1,2]-g[1,0])/2; fxx,fyy,fxy=g[2,1]-2*g[1,1]+g[0,1],g[1,2]-2*g[1,1]+g[1,0],(g[2,2]-g[2,0]-g[0,2]+g[0,0])/4; det=fxx*fyy-fxy*fxy; dx=dy=0.0; peak=g[1,1]; error[p]=np.nan
        if fxx<0 and det>0:
            dx,dy=-(fyy*fx-fxy*fy)/det,-(fxx*fy-fxy*fx)/det; dx,dy=min(max(dx,-1.0),1.0),min(max(dy,-1.0),1.0); peak=g[1,1]+.5*(fx*dx+fy*dy); error[p]=np.sqrt(-(fxx+fyy+2*fxy)/det)
        best[p]=(y+dy)-(x+dx); low=-1e300; at=1
        for i in range(1,nt-1):
            if np.log(M[i,i]+1e-300)>low: low=np.log(M[i,i]+1e-300); at=i
        l,c,h=np.log(M[at-1,at-1]+1e-300),low,np.log(M[at+1,at+1]+1e-300); bend=l-2*c+h
        if bend<0: s=min(max(.5*(l-h)/bend,-1.0),1.0); low=c-.25*(l-h)*s
        ratio[p]=max(2*(peak-low),0.0)
        for k in range(-most,most+1):
            v=0.0
            for i in range(max(0,-k),min(nt,nt-k)): v+=M[i,i+k]*activity[2*i+k]
            out[p,k+most]=np.log(v+1e-300)
    return best/m.H,error/m.H,ratio,out
