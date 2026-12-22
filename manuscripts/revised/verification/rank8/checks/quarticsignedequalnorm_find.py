"""Optional numerical search for valid tangent planes.

All certificates are verified separately in quarticsignedequalnorm.py.
"""
from quarticsignedequalnorm import B,D,eqs,verify
from scipy.optimize import linprog, OptimizeWarning
import numpy as np
import warnings
warnings.filterwarnings('ignore', category=OptimizeWarning)

class Oracle:
    def __init__(self,cuts):
        self.cuts=cuts
        self.tags=[];self.matrix=[];self.mags=[];self.known=set()
        self.multipliers=[]
        self.forms=[]
        for j in range(1,1+len(cuts.rows)):self.insert(-j,())
        for j,(V,C) in enumerate(cuts.forms):
            k=np.array([a for a,v in V]);M=np.array([v for a,v in V])
            self.forms.append((k,M,np.array(C)/B))
        for c in [.25,.30,.35,.40,.45,.50,.55,.60,.65,.70,.75,.8,.85]:
            for j in [1,2]:self.insert(j,(round(B*c),))
        for i in range(6):
            for v in [1,-1,4,-4,12,-12,40,-40,120,-120,400,-400]:
                self.insert(0,tuple(v*B if k==i else 0 for k in range(6)))
    def insert(self,j,T):
        tag=(j,*T)
        if tag not in self.known:
            a=np.array(self.cuts.cut(j,T),dtype=float)/D
            norm=max(1,abs(a).max())
            self.tags.append(tag)
            self.matrix.append(a/norm)
            self.mags.append(norm)
            self.known.add(tag)
    def step(self,x,v):
        old=len(self.matrix)
        # Conic tangents
        for j,(k,M,C) in enumerate(self.forms,1):
            f=M@x
            if np.dot(f*f,k)-C@x>max(1e-9,v*.2):
                self.insert(j,tuple(round(B*float(w)) for w in f))
        ratio=x[9:15]/np.maximum(x[:6],1e-10)
        ratio=np.clip(ratio,-10000,10000)
        if 2*ratio@x[9:15]-(ratio**2)@x[:6]>8+max(1e-9,v*.2):
            self.insert(0,tuple(round(B*float(w)) for w in ratio))
        return len(self.matrix)>old
    def certificate(self,extra,Z,A):
        V=eqs(Z,A);E=np.array(V,dtype=float)/D if V else None
        rows=np.array(extra,dtype=float)/D if extra else None
        for it in range(300):
            H=np.array(self.matrix)
            if extra:H=np.r_[H,rows]
            G=H.copy();G[:,-1]=-1
            res=linprog([0]*15+[1],A_ub=G,b_ub=-H[:,-1],A_eq=E,
                        b_eq=[0]*len(V) if V else None,bounds=(None,None),
                        method='highs-ds',options={'threads':1,'primal_feasibility_tolerance':1e-9,
                            'dual_feasibility_tolerance':1e-9})
            if not res.success:raise ValueError(res.message)
            if res.fun>0:
                m=10**19
                terms=[]
                for tag,norm,w in zip(self.tags,self.mags,res.ineqlin.marginals):
                    if w<-1e-17:terms.append([round(-m*float(w)/norm),*tag])
                ex=[max(0,round(-m*float(w))) for w in res.ineqlin.marginals[len(self.tags):]]
                eq=[round(-m*float(w)) for w in res.eqlin.marginals]
                item=(terms,ex,eq)
                if verify(self.cuts,item,extra,Z,A):return item
            x=res.x.copy();x[-1]=1
            if Z and not extra and not A and it>=12 and res.fun<=0: return None
            if not self.step(x,res.fun):
                if res.fun>1e-9:raise ValueError((Z,A,res.fun,res.message))
                return None
        print("iteration limit",Z,A,flush=True)
        return None
