"""The symmetric four-dimensional action in rows A2 and A3.
All variables are integers.  Test the indicated fourth-degree identity,
then solve for the other two actions without any spectral approximation.
"""
from itertools import combinations, product
from math import isqrt

P = range(4)
pairs = list(combinations(P,2))


def linear(*terms):
    return [[sum(c*A[i][j] for c,A in terms) for j in P] for i in P]


def mul(X,Y):
    return [[sum(X[i][k]*Y[k][j] for k in P) for j in P] for i in P]


def only(X,c):
    return all(t==c for row in X for t in row)


def nonneg(X):
    return min(map(min,X))>=0


I = [[int(i==j) for j in P] for i in P]


def perm(X):
    p=(2,3,0,1)
    return [[X[i][j] for j in p] for i in p]


def key(X):
    return [X[i][i] for i in P]+[X[i][j] for i,j in pairs]


def a2():
    totals=[0]*4
    A=[]
    for x in product(*(range(i%2,15,2) for i in P)):
        loss=206-sum(t*t for t in x)
        if sum(x)!=14 or x[:2]>x[2:] or loss<0:continue
        totals[0]+=1
        choices=[]
        for i,j in pairs:
            a,b=x[i],x[j]
            choices.append([t for t in range(int(i^j==1),isqrt((a+1)*(b+1)-1)+1,2)
                       if min(a,b)<2 or 4*t*t>(2*a-3)*(2*b-3)])
        for y in product(*choices):
            if 2*sum(t*t for t in y)!=loss:continue
            X=[[x[i]*(i==j) for j in P] for i in P]
            for (i,j),t in zip(pairs,y):
                X[i][j]=X[j][i]=t
            if key(X)>key(perm(X)):continue
            totals[1]+=1
            X2=mul(X,X)
            X3=mul(X,X2)
            X4=mul(X,X3)
            if not only(linear((1,X4),(-14,X3),(-5,X2),(18,X),(9,I)),0):continue
            totals[2]+=1
            # (X+2I)Y=2X+7(Y+Z). Use the polynomial identity
            # (X+2I)(-X^3+16X^2-27X+36I)=81I.
            V=linear((1,X2),(-1,I),(-1,X))
            W=linear((-1,X3),(16,X2),(-27,X),(36,I))
            assert only(linear((1,mul(linear((1,X),(2,I)),W)),(-81,I)),0)
            R=mul(W,linear((4,X),(7,V)))
            if any(t%162 for row in R for t in row):continue
            Y=[[t//162 for t in row] for row in R]
            Z=[[V[i][j]//2-Y[i][j] for j in P] for i in P]
            assert only(linear((2,Y),(2,Z),(-1,V)),0)
            if not nonneg(Y) or not nonneg(Z):continue
            if any(Z[i][j]%2!=(i^j==2) for i in P for j in P):continue
            assert all(Y[i][j]%2==X[i][j^2]%2 for i in P for j in P)
            assert mul(X,Y)==linear((2,X),(5,Y),(7,Z))
            assert mul(X,Z)==linear((2,X),(7,Y),(8,Z))
            assert mul(Y,Y)==linear((1,I),(5,X),(16,Y),(20,Z))
            assert mul(Y,Z)==linear((7,X),(20,Y),(24,Z))
            assert mul(Z,Z)==linear((1,I),(8,X),(24,Y),(30,Z))
            totals[3]+=1
            A.append(key(X))
    return totals,sorted(A)


def a3():
    for a,b,c,d in product(range(0,6,2),range(0,17,2),range(1,10,2),range(0,10,2)):
        e,h=10-a,16-b
        if c*c+d*d==1+a*e+b*h and 2*c*d+d*d==a*h+b*e+b*h:
            yield a,b,c,d


def run():
    totals,A=a2()
    B=list(a3())
    assert len(A)==5 and B==[(0,0,1,0),(2,2,3,6),(4,8,5,8)]
    print("A2 module actions",totals)
    for row in A:print(row)
    print("A3 module actions",B)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
