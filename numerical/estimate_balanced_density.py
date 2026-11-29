"""Importance sampling of smooth multiplication-table weighted density.
Samples independent prime valuations using compound Poisson representation.
Bounds factorability via rounded log subset sums (not certified floating point).
"""
import numpy as np
from scipy.optimize import brentq
import math, argparse

def estimate(L,b,M,seed,k=1024):
    rng=np.random.default_rng(seed)
    sieve=np.ones(b+1,dtype=bool);sieve[:2]=False
    for i in range(2,math.isqrt(b)+1):
        if sieve[i]:sieve[i*i::i]=False
    primes=np.flatnonzero(sieve); logs=np.log2(primes); x=.5*math.log2(b)+(L-1)/6; y=2*x
    gamma=brentq(lambda g: np.sum(logs/np.expm1(g*logs*np.log(2)))-y, .001, 4)
    r=np.exp2(-gamma*logs); rates=-np.log1p(-r); rate=rates.sum(); prob=rates/rate
    # geometric PGF = compound Poisson with log-series jump sizes
    sums=np.zeros((M,4)); cutoff=math.floor(k*x)
    lo=np.floor(k*logs).astype(int);hi=np.ceil(k*logs).astype(int)
    for start in range(0,M,1000):
        count=min(1000,M-start);lens=rng.poisson(rate,size=count);ends=np.r_[0,np.cumsum(lens)]
        inds=rng.choice(len(primes),size=ends[-1],p=prob); mult=rng.logseries(r[inds]);
        for j in range(count):
            ii=inds[ends[j]:ends[j+1]];vv=mult[ends[j]:ends[j+1]]
            z=float(np.dot(logs[ii],vv));
            if z>y:continue
            wt=2**((gamma+.5)*(z-y));sums[start+j,0]=wt
            if z<=y-math.log2(b):sums[start+j,3]=wt
            # lower/upper bounds on exact partition: each individual prime copy rounded
            for col,rounded in [(1,hi),(2,lo)]:
                total=int(np.dot(rounded[ii],vv))
                if total>2*cutoff:continue
                bits=1
                for a,v in zip(rounded[ii],vv):
                    # binary decomposition of multiplicity
                    power=1
                    while v:
                        m=min(power,v);bits|=bits<<int(a*m);v-=m;power*=2
                lower=max(0,total-cutoff);width=cutoff-lower+1
                if (bits>>lower)&((1<<width)-1):sums[start+j,col]=wt
    denom=sums[:,0].mean();print(f'L={L} b={b} gamma={gamma:.6f} trials={M} ess={sums[:,0].sum()**2/(sums[:,0]@sums[:,0]):.0f}')
    logW=rate/math.log(2)+(gamma+.5)*y+math.log2(denom)
    H=np.sum((logs*math.log(2))**2*r/(1-r)**2)
    saddle=rate/math.log(2)+(gamma+.5)*y-math.log2((gamma+.5)*math.sqrt(2*math.pi*H))
    print(f'log2 W (importance estimate): {logW:.5f}; saddle: {saddle:.5f}; difference: {logW-saddle:+.5f}')
    for col,name in [(1,'balanced lower'),(2,'balanced upper'),(3,'old conservative')]:
        ratio=sums[:,col].mean()/denom; se=np.std(sums[:,col]-ratio*sums[:,0],ddof=1)/denom/np.sqrt(M)
        print(f'{name}: {ratio:.7g} (SE {se:.3g}), penalty bits {-math.log2(ratio) if ratio>0 else math.inf:.4f}')
    return sums
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('L',type=int);ap.add_argument('b',type=int);ap.add_argument('--samples',type=int,default=50000);ap.add_argument('--seed',type=int,default=20261129);ap.add_argument('--resolution',type=int,default=1024);args=ap.parse_args();estimate(args.L,args.b,args.samples,args.seed,args.resolution)
