"""Last two tuples at order index 38. A mixed matrix element and coupled costs."""
from fractions import Fraction as F
from oct60base import transform, root_bounds, norm, tiny
from oct60twosupport import verify


def hi(x):
    return root_bounds(x)[1]


def bound(case,row):
    # First and second multipliers, third weight, shifts at 20,
    # fixed part at 5, first and second shifts at 12, penalty,
    # two conjugate shifts at 15, transfer and tangent parameters.
    x,y,t,m,n,s,l,h,k,u,v,w,z,r,*tang = map(F,row.split())
    tang = tang or [F(0)]*7
    assert len(tang)==7 and t>0 and s>=0 and l>=0 and k>=0 and r>=0
    assert max(map(abs,[x,y,t,*tang]))<200
    if case!='C':
        assert u==v==w==z==r==0
    if case=='A':
        assert k==l==0
    A=[-a*a for a in tang]
    B=[2*a for a in tang]
    total=x+y+t+sum(A)+sum(B)
    if k:
        cross=(l*l+r*r-root_bounds(2)[0]*l*r)/(4*k)
        if case=='B':
            cross=l*l/(8*k)
        total-=cross*hi(F(1,12))
    if case=='C':
        lo,up=root_bounds(2*(w*w+z*z))
        total-=hi((4*(u*u+v*v)+6*(w*w+z*z)+max((lo-r)**2,(up-r)**2))/20)
    for d,a0,b0,f in ((12,0,1,1),(15,1,0,2),(20,1,1,2),(5,2,0,1),(60,2,1,1)):
        a,b=transform(x,A,a0,b0)
        c,e=transform(y,B,a0,b0)
        if d==12:
            limits=((F(-1,7),s),(F(1),s),(F(-1,5),F(0)),(F(1,35),F(0)))
            first=max([3*t/2]+[abs(g*(a-l))+k*(g-F(1,3))**2-j for g,j in limits])
            second=max([s]+[abs(2*g*c-h)+k/9+j for g,j in limits])
            J=(first+second)/2
        elif d==15:
            a-=u;b-=v;c-=w;e-=z
            def cost(g):
                return max(norm(g*a+e,g*b-c),3*abs(g)*t/2)
            J=(2*cost(1)+cost(F(-1,2)))/3
        elif d==20:
            D={'A':F(1,2),'B':hi(F(1,2)),'C':F(1)}[case]
            J=D*norm(m,n)+max(
                norm(g*p*a-m,g*(p*b+q*t)-n)
                for g in (F(1),F(-1,7))
                for p,q in ((1,1),(F(-1,3),1),(0,F(-1,2)),(0,0)))
        elif d==5:
            J=(abs(a-t-c)+2*abs((a-t)/2+c))/3
        else:
            J=max(abs(a),3*t/2)/2+abs(c)
        total-=f*J*hi(F(1,d))
    return total/8-tiny


def certificates():
    assert (F(11,10)*hi(F(1,12))+(4*hi(2)+hi(5))*hi(F(1,15))/3
            +2*hi(F(1,20))+F('.792')*hi(F(1,5))+F(3,2)*hi(F(1,60))
            +tiny < F('1.993'))
    assert bound('B','100 99 1 33.333 .409 11.314 100 84.857 70.714 0 0 0 0 0')>F(1,7)+tiny
    for case,l,first,second in (
       ('A','.130',
        '4.971 3.971 1 1.657 .509 0 0 3.177 0 0 0 0 0 0',
        '22.364 25.745 5.282 7.031 2.644 0 0 18.703 0 0 0 0 0 0 '
        '.52839 .95488 .84351 .57537 1.34731 1.52979 1.52393'),
       ('C','.125',
        '8.812 7.812 1 0 0 .946 8.812 6.696 5.914 5.754 -2.554 4.313 1.893 6.380',
        '53.144 55.842 7.085 0 0 6.048 55.387 45.362 37.802 33.628 -16.142 26.915 11.134 39.900 '
        '.48353 1.02207 .93301 .48080 1.41276 1.49873 1.63232')):
        l=F(l)
        assert bound(case,first)>l+tiny
        t=F(second.split()[2])
        for u in (l,F(1,7)):
            upper=7-30*u-12*root_bounds(u*(1-6*u))[0]+t*u
            assert bound(case,second)>upper+F(1,100)


def run():
    certificates()
    verify()
    print('Conductor 60. A split support leaves two tuples in one order.')
