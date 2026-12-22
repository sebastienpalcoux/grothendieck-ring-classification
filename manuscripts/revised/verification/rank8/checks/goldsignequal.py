"""Exclusion of a supplementary signed pair of the dimension norm at five."""
from goldsignfour import Q,C,data,opts,root
def cases():
    P=Q(1001,10**8)
    for f,g in ((4,4),(4,5),(4,9),(5,9),(6,6),(7,7)):
        x = 1-Q(1,f)-Q(1,g)
        gamma = Q(528 if f==4 else 764,1000)
        minimum = (1-(Q(1,g) if g>4 else 0)) if f==4 else x
        for i in range(2,12):
            if (i%2==0) != (5 in (f,g)):
                continue
            for k in range(C[i]+1,5*C[i]):
                if i%2==0 and k%5:
                    continue
                w,D,p = data((i,k))
                y = x-w
                O = Q(99999,100000)*(y/gamma)**2
                if y<=Q(49,1000) or O>=Q(1,5) or D*D+Q(5,2)*(y-2*P)**2>1:
                    continue
                for q,b,cost,_ in opts((i,k)):
                    t = max(Q(0),minimum-q)
                    if q*q+t*t/2>1 or cost+t*t/y>8:
                        continue
                    r=2*root((8-cost)*P)
                    if any(10*h*h*O+(h*D+b)**2+
                           Q(5,2)*max(0,h*(y-2*P)+minimum-q-r)**2>limit**2
                           for h,limit in ((0,1),(1,2),(2,3))):
                        continue
                    yield (f,g,i,k,q,b,y)

def run():
    rows=list(cases())
    print('Five, signed pair of equal norm',len(rows))
    for r in rows:print(*r)
    assert rows==[(4,4,3,6,Q(2,3),0,Q(1,6)),
                  (4,4,5,14,Q(3,7),Q(3,7),Q(1,7)),
                  (4,5,8,110,Q(12,55),Q(4,11),Q(27,220)),
                  (6,6,3,5,Q(2,5),Q(-4,5),Q(4,15))]

if __name__=='__main__':
    run()
