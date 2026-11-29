"""Reconstructed from Section 5 of Isogeny_Thesis_Full_List.tex.
Reproduce the fixed-cutoff gate-work proxies; not calibrated security estimates.
"""
import math as m
import numpy as np
from scipy.optimize import brentq
from sympy import primerange


def estimate(k, e, J, b):
    p = k * 2**e - 1
    L = m.log2(p)
    S = 2*m.ceil(L)*2**J
    primes = np.array(list(primerange(2,b+1)), dtype=float)
    ls = np.log(primes)
    lx = .5*m.log(b)+(L-1)*m.log(2)/6
    tau = brentq(lambda t: np.sum(ls*(1/np.expm1(t*ls)+1/(np.exp((1+t)*ls)+1)))-lx,1e-8,4)
    r = np.exp(-tau*ls)
    t = 1/(np.exp((1+tau)*ls)+1)
    means = r/(1-r)+t
    z = np.sum(np.log1p(np.exp(-(1+tau)*ls))-np.log1p(-r))
    H = np.sum(ls**2*(r/(1-r)**2+t*(1-t)))
    logN = ((1+tau)*lx+z-m.log(1+tau)-.5*m.log(2*m.pi*H))/m.log(2)
    g = brentq(lambda x: np.sum(ls/np.expm1(x*ls))-2*lx,1e-8,4)
    r = np.exp(-g*ls)
    H = np.sum(ls**2*r/(1-r)**2)
    z = -np.sum(np.log1p(-r))
    logP = min(0,.5*(m.log(12)-L*m.log(2))+(g+.5)*2*lx+z-m.log(g+.5)-.5*m.log(2*m.pi*H))/m.log(2)
    a = lambda x: np.maximum(1,np.log2(x))
    Q = lambda x: x*a(x)**2*a(a(x))
    c = 3*(primes**2+L*Q(primes))
    logX = lx/m.log(2)
    costs = (3*(b*b+L*Q(b))*logX, logX*np.max(c/np.log2(primes)), np.sum(means*c))
    w = min(2**logN, m.floor((S-L*np.sum(primes**2))/(2*logN+L)))
    base = 15.88+m.log2(2.5)+1.5*logN-.5*m.log2(w)-logP
    return (L,b,logN,logP,J,m.log2(S),m.log2(w),*(base+m.log2(x) for x in costs))


if __name__ == '__main__':
    print('level,log2_p,b,log2_N,log2_P_A,log2_J,log2_S,log2_w,coarse,deterministic,averaged')
    for level, params in zip(('I','III','V'),((3,324,80,27851),(27,500,120,263129),(17,664,160,1042043))):
        print(level+','+','.join(f'{x:.3f}' for x in estimate(*params)))
