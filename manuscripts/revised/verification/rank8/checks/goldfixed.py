"""One or two bounded irrational pairs besides D, with two unbounded statics."""
from fractions import Fraction as Q
from itertools import combinations, product

from golden import pairs, choices, data, root, LIMITS
from threefixed import single, static_data


def two():
    small=list(pairs(80))
    assert max(data(z)[0] for z in pairs(40))<=Q(1,3)
    for z in small:
        w,d,_=data(z)
        if 0<1-2*w and 5*(1-2*w)**2+2*d*d<=1:
            assert z==(1,3)  # previously excluded, including a quartic orbit
    for z,y in combinations(small,2):
        w,d,_=data(z)
        a,c,_=data(y)
        s=1-w-a
        if s<=0 or 5*s*s+d*d+c*c>1:continue
        for (t,e,r,_),(v,b,l,_) in product(choices(z),choices(y)):
            q=1-t-v
            if q*q/s+r+l>8 or q*q+t*t+v*v>1:continue
            if any(5*(k*s+q)**2+(k*d+e)**2+(k*c+b)**2>C*C for k,C in LIMITS):continue
            yield z,y,t,v


def head():
    for z in pairs(500):
        w,d,_=data(z)
        if w<Q(1,10) or z==(1,2):continue
        s=max(Q(0),Q(11,20)-w)
        if 5*s*s+d*d>1:continue
        for t,e,r,_ in choices(z):
            if r>8 or t*t>1 or abs(4*d+e)>3:continue
            gap=5-4*w-t-root((9-(4*d+e)**2)/5)
            assert gap-Q(3,2)>Q(3,20)
            yield z,w,d,t,e,r,gap


def one():
    for z,w,d,t,e,r,gap in head():
        for f in range(4,501):
            bound=Q(4,f)+min(root(Q(8,f)),root(Q(1,2)))
            if gap>2*bound:break
            for g in range(max(5,f),501):
                if gap>bound+Q(4,g)+root(Q(8,g)):break
                s=1-w-Q(1,f)-Q(1,g)
                if s<=0:continue
                if 5*s*s+d*d>1:break
                if f==g:
                    bs=static_data((f,g))
                else:
                    bs=product(single(f),single(g))
                for b,l in bs:
                    u,v=Q(b,f),Q(l,g)
                    if Q(4,f)+u+Q(4,g)+v<gap:continue
                    q=1-u-v-t
                    if t*t+2*u*u+2*v*v+q*q>1 or q*q/s+r+b*u+l*v>8:continue
                    if any(5*(a*s+q)**2+(a*d+e)**2>C*C for a,C in LIMITS):continue
                    yield z,t,e,f,g,b,l,s,q


def reduced(rows):
    for z,t,e,f,g,b,l,s,q in rows:
        if f==g:assert f==5
        if any(h%4==2 for h in (f,g)):
            assert f==4 and g%4==2
            continue
        i,k=z
        if i%3 and not k%2:
            assert t!=data(z)[0]+2*s or e!=-data(z)[1]
            continue
        if 5 in (f,g) and z in ((1,3),(3,6),(3,7)):continue
        yield z,f,g,b,l,s,q


def run():
    assert not list(two())
    rows=list(one())
    print("Golden field with a fixed moving pair, two unbounded statics:",len(rows))
    v=list(reduced(rows))
    print("After two and the parity of the index:",[(z,f,g) for z,f,g,*_ in v])
    for z,f,g,b,l,s,q in v:
        if z==(1,3):
            assert 5*(4*s+q)**2>4 and 4*s+q>0
        elif z==(3,5):assert (f,g)==(4,7)
        else:assert (z,f,g,b)==((3,8),4,5,2)


if __name__=="__main__":
    run()
