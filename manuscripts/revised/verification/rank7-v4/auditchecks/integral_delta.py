"""Record what the revision does to the three former endpoint examples."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from integral_moments import *
def exercise():
    endpoint=[]
    for T in orig.reconstruct(7,orig.expected).values():
        D,d,star,p,N=T
        if D not in (240,560,7224):continue
        count=[0,0,0]
        survives=orig.joint_moments(T,count)
        if survives:endpoint.append(D)
        elif D!=7224:continue
        subs=[tuple(sorted(d[i] for i in S)) for S in subrings(N,star) if len(S)==6]
        bad=sorted(y for y in subs if y not in LOWER[6])
        print('v3 at',D,'dims',sorted(d),'selfdual',sum(i==v for i,v in enumerate(star)),
              'status',count,'quotient failures',[x for x in d if D%x],'rank six',subs,'not listed',bad)
        if survives and D==240:assert 9 in d
        if survives and D==560:assert 15 in d
        if D==7224:
            assert not survives or bad
            if bad:assert bad==[(1,1,2,3,3,12)]
            else:assert subs==[(1,3,3,6,7,8)]
    assert sorted(endpoint)==[240,560,7224]
if __name__=='__main__':exercise()
