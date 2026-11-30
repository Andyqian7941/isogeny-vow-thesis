import math as m
import numpy as np
from scipy.optimize import brentq
from sympy import primerange
print("L2,log2_entries,b,log2work,log2N,success_penalty,log2_memory")
for L,J in [(324+m.log2(3),80),(500+m.log2(27),120),(664+m.log2(17),160)]:
 S=2*m.ceil(L)*2**J
 results=[]
 for b in primerange(2,200):
  ls=np.log(np.array(list(primerange(2,b+1)),dtype=float)); lx=.5*m.log(b)+(L-1)*m.log(2)/6
  tau=brentq(lambda t: np.sum(ls*(1/np.expm1(t*ls)+1/(np.exp((1+t)*ls)+1)))-lx,1e-8,4)
  r=np.exp(-tau*ls); t=1/(np.exp((1+tau)*ls)+1)
  z=np.sum(np.log1p(np.exp(-(1+tau)*ls))-np.log1p(-r)); H=np.sum(ls**2*(r/(1-r)**2+t*(1-t)))
  lnN=(1+tau)*lx+z-m.log(1+tau)-.5*m.log(2*m.pi*H); N=m.exp(lnN)
  g=brentq(lambda g: np.sum(ls/np.expm1(g*ls))-2*lx,1e-8,4); r=np.exp(-g*ls); H=np.sum(ls**2*r/(1-r)**2); z=-np.sum(np.log1p(-r)); logP=min(0,.5*(m.log(12)-L*m.log(2))+(g+.5)*2*lx+z-m.log(g+.5)-.5*m.log(2*m.pi*H))/m.log(2)
  A=lambda x:max(1,m.log2(x)); F=lambda x:x*A(x)*A(A(x)); Q=lambda x:F(x)*A(x)
  mem=N*(2*L+m.log2(N)+lx/m.log(2)); db=L*sum(int(l)**2 for l in primerange(2,b+1));
  work=3*((N+b**3*lx/m.log(2))*Q(N+b)/(N+b)+N*Q(b)/b*(L+m.log2(b)))
  gate=15.88+m.log2(work)-logP
  if mem+db<=S: results.append((gate,b,m.log2(N),-logP,m.log2(mem+db)))
 gate, b, logN, penalty, memory = min(results)
 print(f"{L:.9f},{J},{b},{gate:.9f},{logN:.9f},{penalty:.9f},{memory:.9f}")
