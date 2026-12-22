"""One bounded moving pair, signed order with discriminant five."""
from fractions import Fraction as Q
from golden import chars, data
from signedfive import indicators


def cases():
    for f,g in ((4,4),(4,5),(4,9),(5,9),(6,6),(7,7)):
        x = 1-Q(1,f)-Q(1,g)
        gamma = Q(528 if f==4 else 764,1000)
        minimum = (1-(Q(1,g) if g>4 else 0)) if f==4 else x
        for i in range(2,12):
            if (i%2==0) != (5 in (f,g)):
                continue
            C,d = chars(i)
            for k in range(d+1,7*C):
                if i%2==0 and k%5:
                    continue
                w,D,p = data((i,k))
                y = x-w
                O = (y/gamma)**2
                if y<=0 or O>=Q(1,5) or D*D+Q(5,2)*y*y>1:
                    continue
                for q,b,cost,_ in indicators((i,k)):
                    t = max(Q(0),minimum-q)
                    if q*q+t*t/2>1 or cost+t*t/y>8:
                        continue
                    if any(10*h*h*O+(h*D+b)**2+
                           Q(5,2)*max(0,h*y+minimum-q)**2>limit**2
                           for h,limit in ((0,1),(1,2),(2,3))):
                        continue
                    yield (f,g,i,k,q,b)


def run():
    rows = list(cases())
    assert rows == [(4,4,3,6,Q(2,3),0),(4,4,5,14,Q(3,7),Q(3,7)),
                    (6,6,3,5,Q(2,5),-Q(4,5))]
    print("Signed pairs at five with one fixed pair")
    for row in rows:
        print(*row)


if __name__=="__main__":
    run()
