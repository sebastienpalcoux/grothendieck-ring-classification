"""The two angular tests with four positions on each five-support."""
from fractions import Fraction as F
from oct60base import root_bounds, tiny
from oct60half import lower
from oct60twosupport import verify


def certificates():
    for u in (3,4):
        k = tuple(F(v,4) for v in (4,4,u,2,6-u,0,0,4,4,4-2*u,0,2*u-8))
        cap = F(792 if u==3 else 914,1000)
        assert F(914,1000)**2*F(u,4) <= cap**2

        def test(x,y,d,h,t,*a):
            x,y,d,h,t = (F(z,10000) for z in (x,y,d,h,t))
            a = [F(z,10000) for z in (a or (0,)*7)]
            A = [-r*r-(-1)**(i//2)*(d+h) for i,r in enumerate(a,1)]
            B = [2*r-(-1)**(i//2)*h for i,r in enumerate(a,1)]
            assert len(a)==7 and d>=0 and h>=0
            bound = lower(k,(x-d-h,y-h,0),A,B,t)
            return bound-root_bounds(F(1,5))[1]*(d*F(20,57)+h*cap)

        if u == 3:
            points = (F(1316,10000),F(1,7))
            first = (20278,3442,855,430,10000)
            rows = ((94667,33209,6450,1032,49046,
                     11710,12437,11444,11210,6316,9412,8419),)
        else:
            points = (F(1248,10000),F(129,1000),F(1,7))
            first = (15000,3104,237,388,10000)
            rows = ((208570,58460,12050,2760,119620,
                     10930,17010,9590,11760,4830,12130,6970),
                    (114750,38520,10240,340,58490,
                     10790,16140,9870,11650,4970,12560,6730))
        assert test(*first)>points[0]+F(1,100000)+tiny
        assert len(rows)+1==len(points)
        for line,l,r in zip(rows,points,points[1:]):
            bound = test(*line)
            for z in (l,r):
                t=F(line[4],10000)
                assert bound>7-30*z-12*root_bounds(z*(1-6*z))[0]+t*z+F(1,10000)


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    verify()
    print("Conductor 60. The two angular tests leave 190 tuples in 19 orders.")


if __name__ == "__main__":
    run()
