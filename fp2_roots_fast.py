from pathlib import Path
import ctypes as c
from fp2_roots import root_solver as fallback
try:
    lib=c.CDLL(str(Path(__file__).with_name('fp2_roots_native.so')))
    lib.fp2_roots.argtypes=[c.c_uint64,c.c_int,c.POINTER(c.c_uint64),c.POINTER(c.c_uint64)]
    lib.fp2_roots.restype=c.c_int
except OSError:
    lib=None
def root_solver(p):
    if lib is None or p>=2**62:return fallback(p)
    py=fallback(p)
    def solve(f):
        n=len(f)-1
        a=(c.c_uint64*(2*(n+1)))(*(x for pair in f for x in pair));b=(c.c_uint64*(2*n))()
        r=lib.fp2_roots(p,n,a,b)
        if r!=n:return py(f)
        return sorted(b[2*i]+p*b[2*i+1] for i in range(n))
    return solve
