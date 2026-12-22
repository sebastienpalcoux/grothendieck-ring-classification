from quartictransitivecuts import *
import numpy as np
from scipy.optimize import linprog
import warnings
warnings.filterwarnings('ignore',category=Warning)
class Oracle:
    def __init__(self,c):
        self.c=c
        self.tags=[];self.matrix=[];self.mags=[];self.known=set()
        self.forms=[]
        for j in range(1,1+len(c.rows)):self.insert(-j,())
        for t,b in c.cones:
            a,f,g=zip(*t)
            self.forms.append((np.array(a)/GRID,np.array(f),np.array(g),np.array(b)/GRID))
        for _ in (0,):
            for j in range(3):
                for d in [.30,.42,.54,.64]:
                    a,f,g,b=self.forms[j]
                    n=sum((g[:,-1]==1)&(g[:,0]==0))
                    q0=[round(GRID*d)]+[round(GRID*(1-d)/(len(a)-1-(j==2)))]*(len(a)-1-(j==2))
                    if j==2:q0.append(round(.35*GRID))
                    self.insert(j,q0)
    def insert(self,j,V):
        tag=(j,*V)
        if tag in self.known:return
        a=np.array(self.c.cut(j,V),dtype='float64')/D
        norm=max(1,abs(a).max())
        self.tags.append(tag);self.known.add(tag)
        self.matrix.append(a/norm);self.mags.append(norm)
    def step(self,x,z):
        n=len(self.matrix)
        for j,(a,f,g,b) in enumerate(self.forms):
            u=f@x;v=g@x
            v=np.maximum(v,1e-10)
            y=np.clip(u/v,-1000000,1000000)
            t=(a*y)@(2*u-y*v)-b@x
            if t>max(1e-8,z*.15):self.insert(j,[round(float(t)*GRID) for t in y])
        return len(self.matrix)>n
    def cert(self,extra=(),it=25,verbose=False):
        E=np.array(extra,dtype=float)/D
        if len(E):
            norms=np.maximum(1,abs(E).max(axis=1))
            E=E/norms[:,None]
        for _ in range(it):
            M=np.array(self.matrix)
            if len(E):M=np.r_[M,E]
            L=M.copy();L[:,-1]=-1
            ans=linprog([0]*19+[1],A_ub=L,b_ub=-M[:,-1],bounds=(None,None),
                        method='highs-ds',options={'threads':1,
                            'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
            if not ans.success:
                if verbose:print(ans.message)
                return None
            if ans.fun>0:
                m=10**45
                t=[[round(-m*float(v)/n),*tag] for v,n,tag in zip(ans.ineqlin.marginals,self.mags,self.tags) if v<-1e-15]
                e=[max(0,round(-m*float(v)/n)) for v,n in zip(ans.ineqlin.marginals[len(self.matrix):],norms if len(E) else ())]
                if verify(self.c,(t,e),extra):return t,e
            x=ans.x.copy();x[-1]=1
            if not self.step(x,ans.fun):
                if verbose:print('no',ans.fun,np.round(x,4))
                return None
        if verbose:print('timeout',ans.fun,np.round(x,4))
        return None

from quartictransitive import *
class Make:
    def __init__(self):
        self.i=0
        self.data=[]
        self.prev=None
    def __call__(self,poly,extra,required=False):
        if self.prev is not poly or len(self.O.matrix)>450:
            self.O=Oracle(poly)
            self.prev=poly
        w=self.O.cert(extra,it=80 if required else 24)
        if required and w is None:
            self.O=Oracle(poly)
            w=self.O.cert(extra,it=130,verbose=True)
        if required and w is None:print('!!!!!',poly.ds,flush=True)
        self.i+=1
        self.data.append(w)
        return w is not None

if __name__=='__main__':
    assert __debug__
    tape=Make()
    run(tape)
    Path(__file__).with_name('quartictransitive.json').write_text(json.dumps(tape.data,separators=(',',':'))+'\n')
