"""Optional search for the supporting inequalities. Requires SciPy."""
from quarticlongcuts import *
from scipy.optimize import linprog
import numpy as np
import warnings
warnings.filterwarnings('ignore',category=Warning)
U=10**8

class Finder:
    def __init__(self,c):
        n=self.n=c.count
        self.c=c
        def vec(row):
            v=np.zeros(n+1)
            for k,x in row.items():v[k]=float(x)
            return v
        self.vec=vec
        self.orig=[vec(r)for r in c.rows]
        self.forms=[np.array([[vec(v) for v in row]for row in m]) for m in c.forms]
        self.matrix=[];self.witness={}
        self.sizes=[]
        self.tags=[]
        for i,row in enumerate(self.orig):self.insert([i],row)
    def insert(self,tag,a):
        m=max(abs(a))
        if not m:return
        if not any(a[:-1]) and a[-1]>=0:return
        key=tuple(tag)
        if key in self.witness:return
        self.witness[key]=len(self.matrix)
        self.matrix.append(a/m)
        self.sizes.append((U**2 if len(tag)>1 else 1)*m)
        self.tags.append(tag)
    def step(self,x,z):
        N=len(self.matrix)
        for j,A in enumerate(self.forms):
            m=A@x
            w,T=np.linalg.eigh(m)
            for v,b in zip(w,T.T):
                if v>=min(-1.e-10,z*.08):break
                d=[int(k) for k in (U*b).round()]
                b=np.array(d,dtype=float)/U
                self.insert([j]+d,np.einsum('i,ijn,j->n',b,A,b))
        return len(self.matrix)>N
    def cert(self,itr=55,pr=False):
        for j in range(itr):
            A=-np.array(self.matrix)
            b=-A[:,-1].copy()
            A[:,-1]=-1.
            z=linprog([0]*self.n+[1],A_ub=A,b_ub=b,bounds=(None,None),
                method='highs-ds',options={'threads':1,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
            if not z.success:
                if pr:print('error',z.message)
                return
            m=z.fun
            if m>1.e-11:
                res=[[int(round(-1.e41*f/k)),*tag]for f,k,tag in zip(z.ineqlin.marginals,self.sizes,self.tags) if f<-1.e-15]
                if self.c.verify(res):return res
            self.x=z.x.copy();self.x[-1]=1.
            if not self.step(self.x,m):
                if pr:print('bail',round(m,7),np.round(self.x,4))
                return
        if pr:print('limit',m)

def generate(module,problems):
    from pathlib import Path
    import json
    out=[]
    for j,(name,c) in enumerate(problems()):
        cert=Finder(c).cert(90)
        if not cert:
            print('No certificate',name,j,c.data[:3],flush=True)
            raise ArithmeticError
        out.append(cert)
    Path(__file__).with_name(module+'.json').write_text(json.dumps(out,separators=(',',':'))+'\n')

if __name__=='__main__':
    from quarticlong60 import problems
    generate('quarticlong60',problems)
    from quarticlong85 import problems
    generate('quarticlong85',problems)
