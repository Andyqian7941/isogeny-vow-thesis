"""Elementary polynomial arithmetic over Fp², with operation counters."""
from collections import Counter

def arithmetic(p):
 Z=(0,0);O=(1,0);counts=Counter()
 def add(a,b):
  counts["add"]+=1
  return ((a[0]+b[0])%p,(a[1]+b[1])%p)
 def neg(a):return (-a[0]%p,-a[1]%p)
 def sub(a,b):return add(a,neg(b))
 def mul(a,b):
  counts["mul"]+=1
  return ((a[0]*b[0]-a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
 def inv(a):
  counts["inv"]+=1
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
 return Z,O,add,sub,mul,inv,prod,div,gcd,ppow,trim,counts
