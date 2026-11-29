import random

def root_solver(p):
 Z=(0,0); O=(1,0); rng=random.Random(p^12345)
 def add(a,b):return ((a[0]+b[0])%p,(a[1]+b[1])%p)
 def sub(a,b):return ((a[0]-b[0])%p,(a[1]-b[1])%p)
 def mul(a,b):return ((a[0]*b[0]-a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
 def inv(a):
  d=pow((a[0]**2+a[1]**2)%p,-1,p);return (a[0]*d%p,-a[1]*d%p)
 def trim(a):
  while a and a[-1]==Z:a.pop()
  return a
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
 def prod(a,b,f):
  if not a or not b:return []
  c=[Z]*(len(a)+len(b)-1)
  for i,u in enumerate(a):
   for j,v in enumerate(b):c[i+j]=add(c[i+j],mul(u,v))
  return div(trim(c),f)[1]
 def power(a,k,f):
  r=[O]
  while k:
   if k&1:r=prod(r,a,f)
   k>>=1
   if k:a=prod(a,a,f)
  return r
 def sqrt(a):
  x=pow(a,(p+1)//4,p);return x if x*x%p==a else None
 def sqrt2(a):
  u,v=a
  if not v:
   x=sqrt(u);return (x,0) if x is not None else (0,sqrt(-u%p))
  n=sqrt((u*u+v*v)%p)
  if n is None:return None
  for t in (n,-n):
   x=sqrt((u+t)*((p+1)//2)%p)
   if x:return (x,v*pow(2*x,-1,p)%p)
 def roots(f):
  n=len(f)-1
  if n==1:return [mul(sub(Z,f[0]),inv(f[1]))]
  if n==2:
   c,b,a=f;d=sqrt2(sub(mul(b,b),mul((4,0),mul(a,c))));assert d is not None
   z=inv(mul((2,0),a));return [mul(sub(d,b),z),mul(sub(sub(Z,d),b),z)]
  d=gcd(f,trim([mul((i,0),f[i]) for i in range(1,len(f))]))
  if 1<len(d)<len(f):
   q,r=div(f,d);assert not r;return roots(d)+roots(q)
  for _ in range(128):
   h=power([(rng.randrange(p),rng.randrange(p)),O],(p*p-1)//2,f)
   if not h:continue
   h[0]=sub(h[0],O);d=gcd(f,trim(h))
   if 1<len(d)<len(f):
    q,r=div(f,d);assert not r;return roots(d)+roots(q)
  raise RuntimeError('split failed')
 def solve(f):
  rr=roots(f);assert len(rr)==len(f)-1
  for z in rr:
   r=Z
   for c in reversed(f):r=add(mul(r,z),c)
   assert r==Z
  return sorted(a+b*p for a,b in rr)
 return solve
