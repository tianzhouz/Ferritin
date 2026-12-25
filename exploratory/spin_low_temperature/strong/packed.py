import ctypes as ct
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
fn=ct.CDLL(str(Path(__file__).with_name("kernel.dll"))).apply
fn.argtypes=[ct.c_int]*4+[ct.c_void_p]*10
fn.restype=None
def packed(L,W,V,R,idx):
    w=W.shape[1];l=len(L)*W.shape[2];r=len(R)*V.shape[2]
    a=np.tensordot(L,W,axes=(1,0)).transpose(2,1,4,0,3).reshape(w*l,l)
    b=np.tensordot(R,V,axes=(1,1)).transpose(2,3,0,4,1).reshape(w*r,r)
    def arrays(m):
        h=csr_matrix(m,dtype=float)
        return [h.indptr.astype(np.int32),h.indices.astype(np.int32),h.data]
    k=np.ascontiguousarray(idx,dtype=np.int32)
    buf=[k]+arrays(a)+arrays(b)
    args=[w,l,r,len(k)]+[x.ctypes.data for x in buf]
    tmp=np.empty(l*r)
    def mv(x):
        x=np.ascontiguousarray(x,dtype=float)
        if x.size!=len(k): raise ValueError()
        y=np.zeros(len(k))
        fn(*args,x.ctypes.data,y.ctypes.data,tmp.ctypes.data)
        return y
    mv.keep=buf
    return mv
