"""Toy vOW cost-averaging pilot; Python 3, NumPy, SymPy.
For l=2,3,5,7, specialize the genus-zero X_0(l) j maps.
Cost is a proxy, not elapsed arithmetic time. No path recovery.
"""
import argparse,csv,math,random
from collections import Counter
from functools import lru_cache
import numpy as np
import sympy as sp
T=sp.symbols('t')
A={2:(T+16)**3,3:(T+27)*(T+3)**3,5:(T*T+10*T+5)**3,7:(T*T+13*T+49)*(T*T+5*T+1)**3}
B={2:(T+256)**3,3:(T+27)*(T+243)**3,5:(T*T+250*T+3125)**3,7:(T*T+13*T+49)*(T*T+245*T+2401)**3}
AC={l:[int(c) for c in reversed(sp.Poly(a,T).all_coeffs())] for l,a in A.items()}
BC={l:[int(c) for c in reversed(sp.Poly(a,T).all_coeffs())] for l,a in B.items()}
def graph(p):
 assert p%4==3 and sp.isprime(p) and p>7
 Z=(0,0);O=(1,0);rng=random.Random(p)
 def add(a,b):return ((a[0]+b[0])%p,(a[1]+b[1])%p)
 def neg(a):return (-a[0]%p,-a[1]%p)
 def sub(a,b):return add(a,neg(b))
 def mul(a,b):return ((a[0]*b[0]-a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
 def inv(a):
  d=pow((a[0]**2+a[1]**2)%p,-1,p);return (a[0]*d%p,-a[1]*d%p)
 def trim(a):
  while a and a[-1]==Z:a.pop()
  return a
 def prod(a,b):
  if not a or not b:return []
  c=[Z]*(len(a)+len(b)-1)
  for i,u in enumerate(a):
   for j,v in enumerate(b):c[i+j]=add(c[i+j],mul(u,v))
  return trim(c)
 def div(a,b):
  a=a[:];q=[Z]*max(0,len(a)-len(b)+1);ib=inv(b[-1])
  while len(a)>=len(b):
   k=len(a)-len(b);z=mul(a[-1],ib);q[k]=z
   for i,c in enumerate(b):a[k+i]=sub(a[k+i],mul(z,c))
   trim(a)
  return trim(q),a
 def gcd(a,b):
  while b:a,b=b,div(a,b)[1]
  return a
 def ppow(a,k,f):
  r=[O]
  while k:
   if k&1:r=div(prod(r,a),f)[1]
   k>>=1
   if k:a=div(prod(a,a),f)[1]
  return r
 def sqrt(a):
  a%=p;x=pow(a,(p+1)//4,p);return x if x*x%p==a else None
 def sqrt2(a):
  u,v=a
  if not v:
   x=sqrt(u);return (x,0) if x is not None else (0,sqrt(-u))
  n=sqrt(u*u+v*v)
  if n is None:return None
  for t in (n,-n):
   x=sqrt((u+t)*((p+1)//2))
   if x:return (x,v*pow(2*x,-1,p)%p)
  return None
 def roots(f):
  n=len(f)-1
  if n==1:return [mul(neg(f[0]),inv(f[1]))]
  if n==2:
   c,b,a=f;d=sqrt2(sub(mul(b,b),mul((4,0),mul(a,c))));assert d is not None
   z=inv(mul((2,0),a));return [mul(sub(d,b),z),mul(sub(neg(d),b),z)]
  d=gcd(f,trim([mul((i,0),f[i]) for i in range(1,len(f))]))
  if 1<len(d)<len(f):
   q,r=div(f,d);assert not r;return roots(d)+roots(q)
  for _ in range(128):
   h=ppow([(rng.randrange(p),rng.randrange(p)),O],(p*p-1)//2,f)
   if not h:continue
   h[0]=sub(h[0],O);d=gcd(f,trim(h))
   if 1<len(d)<len(f):
    q,r=div(f,d);assert not r;return roots(d)+roots(q)
  raise RuntimeError('split failed')
 def ev(co,t):
  v=Z
  for c in reversed(co):v=add(mul(v,t),(c%p,0))
  return v
 @lru_cache(None)
 def neighbors(j,l):
  f=[(c%p,0) for c in AC[l]];f[1]=sub(f[1],(j%p,j//p));rr=roots(f)
  recon=[O]
  for t in rr:recon=prod(recon,[neg(t),O])
  assert recon==f
  out=[]
  for t in rr:
   tl=O
   for _ in range(l):tl=mul(tl,t)
   a,b=mul(ev(BC[l],t),inv(tl));out.append(a+p*b)
  assert len(out)==l+1
  return tuple(sorted(out))
 return neighbors

def prepare(p,X,b,start,nb):
 H=[];C=[];primes=[l for l in A if l<=b];logp=math.log2(p)
 def walk(j,prev,seq,k,c):
  if k==len(seq):H.append(j);C.append(c);return
  l=seq[k];ns=list(nb(j,l))
  if k and seq[k-1]==l:ns.remove(prev)
  for z in ns:walk(z,j,seq,k+1,c)
 for n in range(1,X+1):
  a=n;seq=[]
  for l in primes:
   while a%l==0:seq.append(l);a//=l
  if a==1:
   psi=n
   for l in sorted(set(seq)):psi=psi//l*(l+1)
   before=len(H);walk(start,None,seq,0,sum(l*l+l*logp for l in seq));assert len(H)-before==psi
 return np.array(H,dtype=np.int64),np.array(C)

def version(raw,ids,C,p,w,mode,seed,legacy=False):
 N=len(C);K=int(ids.max())+1;theta=min(1.,2.25*math.sqrt(w/N));d=max(1,min(N,round(theta*N)))
 rg,rd,rs,ra=[np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(4)]
 f=rg.integers(N,size=K)[ids].tolist();cost=C.tolist();raw=raw.tolist();ids=ids.tolist()
 if mode=='prefix':D=np.arange(N)<d
 elif mode=='subset':D=np.zeros(N,dtype=bool);D[rd.choice(N,d,replace=False)]=True
 else:D=rd.random(N)<theta
 D=D.tolist();density=sum(D)/N;cap=math.ceil(20/theta);addr=ra.integers(w,size=N).tolist()
 q=[0,0,0];z=[0.,0.,0.];table={};done=attempts=discarded=zero_trails=matches=merges=hash_only=equal_raw=conjugate=real=0
 def step(i,k):q[k]+=1;z[k]+=cost[i];return f[i]
 def conj(j):return j%p+p*((-(j//p))%p)
 while done<10*w:
  attempts+=1
  if attempts>10000*w:raise RuntimeError('version stalled')
  s=int(rs.integers(N));a=s;length=0
  while length<cap and ((legacy and length==0) or not D[a]):a=step(a,0);length+=1
  if not D[a]:discarded+=1;continue
  done+=1;zero_trails+=length==0;slot=addr[a]
  if slot in table and table[slot][0]==a:
   matches+=1;_,v,k=table[slot];u=s;h=length
   while h>k:u=step(u,1);h-=1
   while k>h:v=step(v,1);k-=1
   while u!=v and h:
    a0,b0=u,v;u=step(u,1);v=step(v,1);h-=1
    if u==v:
     merges+=1
     for x in (a0,b0):q[2]+=1;z[2]+=cost[x]
     if ids[a0]!=ids[b0]:hash_only+=1
     elif raw[a0]==raw[b0]:equal_raw+=1;real+=raw[a0]//p==0
     elif raw[a0]==conj(raw[b0]):conjugate+=1
     else:raise AssertionError('invalid equivalence')
     break
   if legacy:table[slot]=(a,s,length)
  else:table[slot]=(a,s,length)
 return dict(Q_gen=q[0],Z_gen=z[0],Q_replay=q[1],Z_replay=z[1],Q_verify=q[2],Z_verify=z[2],Q=sum(q),Z=sum(z),density=density,attempts=attempts,discarded=discarded,zero_trails=zero_trails,matches=matches,merges=merges,hash_only=hash_only,equal_raw=equal_raw,conjugate=conjugate,real=real,usable=int(conjugate+real>0))

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--config',action='append',help='p,X,b');ap.add_argument('--curves',type=int,default=3);ap.add_argument('--curve-indices',help='comma-separated zero-based indices among generated starts');ap.add_argument('--versions',type=int,default=24);ap.add_argument('--memory',default='64');ap.add_argument('--seed',type=int,default=73921);ap.add_argument('--output',default='observations.csv');ap.add_argument('--modes',default='prefix,bernoulli');ap.add_argument('--maps',default='canonical');ap.add_argument('--legacy',action='store_true');ap.add_argument('--walk-length',type=int,default=40);ap.add_argument('--nonbacktracking',action='store_true');args=ap.parse_args()
 configs=[tuple(map(int,s.split(','))) for s in args.config] if args.config else [(10007,32,3),(100003,40,5),(1000000007,48,7)]
 gs={};writer=None
 with open(args.output,'w',newline='') as fp:
  for p,X,b in configs:
   assert b in A
   if p not in gs:gs[p]=graph(p)
   nb=gs[p];sr=random.Random(args.seed+p);starts=[]
   while len(starts)<args.curves:
    j=1728%p
    prev=None
    for _ in range(args.walk_length):
     ns=list(nb(j,2))
     if args.nonbacktracking and prev is not None:ns.remove(prev)
     prev,j=j,sr.choice(ns)
    if j not in starts:starts.append(j)
   selected=set(map(int,args.curve_indices.split(','))) if args.curve_indices else set(range(args.curves))
   if not selected or not selected <= set(range(args.curves)):ap.error('curve indices must be within generated starts')
   for ci,start in enumerate(starts):
    if ci not in selected:continue
    H,C=prepare(p,X,b,start,nb);N=len(H);mean=float(C.mean());canonical=np.minimum(H,H%p+p*((-(H//p))%p));cnt=Counter(H.tolist());claws=sum(v*cnt.get(j%p+p*((-(j//p))%p),0) for j,v in cnt.items() if j//p)//2;real_pairs=sum(v*(v-1)//2 for j,v in cnt.items() if j//p==0)
    print('map',p,X,b,ci,N,len(cnt),'golden pairs',claws+real_pairs,flush=True)
    for mapmode in args.maps.split(','):
     _,ids,counts=np.unique(H if mapmode=='raw' else canonical,return_inverse=True,return_counts=True)
     for den in map(int,args.memory.split(',')):
      w=max(1,round(N/den))
      for mode in args.modes.split(','):
       for v in range(args.versions):
        r=version(H,ids,C,p,w,mode,[args.seed,p,X,b,ci,den,v],args.legacy)
        row=dict(p=p,X=X,b=b,curve=ci,start_j=int(start),N=N,K=len(counts),max_fibre=int(counts.max()),fibre_second_moment=float(np.dot(counts,counts)/N),golden_pairs=claws+real_pairs,conjugate_pairs=claws,real_pairs=real_pairs,mean_C=mean,max_C=float(C.max()),w=w,memory_den=den,map=mapmode,dp=mode,version=v,legacy=int(args.legacy),walk_length=args.walk_length,nonbacktracking=int(args.nonbacktracking),**r)
        if writer is None:writer=csv.DictWriter(fp,fieldnames=list(row));writer.writeheader()
        writer.writerow(row)
      fp.flush()
if __name__=='__main__':main()
