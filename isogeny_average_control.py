import numpy as np, random, math, statistics, csv
from collections import Counter
from functools import lru_cache
import sympy as sp
# Derive Phi_l by eliminating the genus-zero X_0(l) parameter.
t,x,y=sp.symbols('t x y')
def polynomial(l):
 if l==2: a,b=(t+16)**3,(t+256)**3; k=2
 else: a,b=(t+27)*(t+3)**3,(t+27)*(t+243)**3; k=3
 return sp.Poly(sp.resultant(a-x*t,b-y*t**k,t),x,y).primitive()[1]
phis={l:polynomial(l) for l in (2,3)}
print(phis,flush=True)
def experiment(p,X,w,m=128,random_dp=False):
 # p=3 mod 4; Fp2=Fp[i], i^2=-1.
 A=np.tile(np.arange(p,dtype=np.int64),p); B=np.repeat(np.arange(p,dtype=np.int64),p)
 def mul(a,b): return ((a[0]*b[0]-a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
 def power(a,k):
  r=(1,0)
  for _ in range(k): r=mul(r,a)
  return r
 @lru_cache(None)
 def neighbors(j,l):
  coeff=[(0,0) for _ in range(l+2)]
  for (i,k),c in phis[l].terms():
   u=power((j%p,j//p),i); c=int(c)%p
   coeff[k]=((coeff[k][0]+c*u[0])%p,(coeff[k][1]+c*u[1])%p)
  a,b=0,0
  for c,d in reversed(coeff): a,b=(a*A-b*B+c)%p,(a*B+b*A+d)%p
  roots=np.flatnonzero((a==0)&(b==0)); out=[]
  for r in roots:
   r=int(r); z=(r%p,r//p); c=coeff[:]
   while len(c)>1:
    q=[(0,0)]*(len(c)-1); q[-1]=c[-1]
    for k in range(len(q)-2,-1,-1):
     u=mul(z,q[k+1]); q[k]=((c[k+1][0]+u[0])%p,(c[k+1][1]+u[1])%p)
    u=mul(z,q[0]); rem=((c[0][0]+u[0])%p,(c[0][1]+u[1])%p)
    if rem!=(0,0): break
    out.append(r); c=q
  assert len(out)==l+1,(p,j,l,out)
  return tuple(sorted(out))
 rng=random.Random(p); start=1728%p
 for _ in range(12): start=rng.choice(neighbors(start,2))
 H=[]; C=[]
 def walk(j,prev,seq,k,c):
  if k==len(seq): H.append(j); C.append(c); return
  l=seq[k]; ns=list(neighbors(j,l))
  if k and seq[k-1]==l: ns.remove(prev)
  for z in ns: walk(z,j,seq,k+1,c+l*l+l*math.log2(p))
 for n in range(1,X+1):
  a=n; seq=[]
  for l in (2,3):
   while a%l==0: seq.append(l); a//=l
  if a==1: walk(start,None,seq,0,0)
 N=len(H); mean=statistics.mean(C); D=min(N,max(1,round(2.25*math.sqrt(w/N)*N))); cap=math.ceil(20*N/D)
 rows=[]
 for v in range(m):
  dist=set(rng.sample(range(N),D)) if random_dp else set(range(D)); salt=rng.getrandbits(64)
  g={j:rng.randrange(N) for j in sorted(set(H))}; f=[g[j] for j in H]; Q=0; Z=0; table={}; done=0; attempts=0
  def step(i):
   nonlocal Q,Z
   Q+=1; Z+=C[i]; return f[i]
  while done<10*w:
   attempts+=1
   if attempts>10000*w: raise RuntimeError('insufficient distinguished trails')
   s=rng.randrange(N); a=s; length=0
   while length<cap:
    a=step(a); length+=1
    if a in dist: break
   if a not in dist: continue
   done+=1; addr=hash((salt,a))%w
   if addr in table and table[addr][0]==a:
    _,b,k=table[addr]; u=s; h=length
    while h>k: u=step(u); h-=1
    while k>h: b=step(b); k-=1
    while u!=b and h:
     u=step(u); b=step(b); h-=1
   table[addr]=(a,s,length)
  rows.append((p,X,w,N,len(set(H)),start,v,Q,Z,mean,random_dp))
 r=sum(z[8] for z in rows)/(mean*sum(z[7] for z in rows)); se=statistics.stdev(z[8]/mean-r*z[7] for z in rows)/(math.sqrt(m)*statistics.mean(z[7] for z in rows))
 print(p,X,w,N,len(set(H)),start,random_dp,r,r-1.96*se,r+1.96*se,flush=True); return rows
if __name__=='__main__':
 rows=[]
 for p,X,w in [(107,12,4),(431,18,8),(1019,24,8)]: 
  for random_dp in (False,True): rows+=experiment(p,X,w,random_dp=random_dp)
 with open('isogeny_average_control.csv','w') as f:
  wr=csv.writer(f); wr.writerow(['p','X','w','N','distinct_endpoints','start_j_encoding','version','Q','Z','mean_C','random_dp']); wr.writerows(rows)
