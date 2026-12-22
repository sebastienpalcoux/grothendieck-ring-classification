"""The two ordinary small columns and the two rotations beside a four."""
from quarticlongfour import F,base,eights,separate,shortlist,mat,Path,json,product
from quarticlongresidue import matS

def psd(M):
    if not M:return True
    a=M[0][0]
    if a<0:return False
    if a==0:
        return not any(M[0]) and psd([r[1:]for r in M[1:]])
    return psd([[a*x-p[0]*y for x,y in zip(p[1:],M[0][1:])] for p in M[1:]])

def block(A,B,C):
    return ([r+s for r,s in zip(A,B)]+[list(r)+s for r,s in zip(zip(*B),C)])

def dot(x,y):return sum(i*j for i,j in zip(x,y))

def plus():
    # Columns of eight times S and V, first coordinate on P/2.
    for a,b in product((0,2),(-2,0,2)):
        d=-(a+b)//2
        if a*a+b*b+2*d*d>4+2*a:continue
        for z in range(-8,9):
            x=4-2*b-2*z
            if (x-b)%2 or (z-d)%2:continue
            S=[[4,2*a,2*b,2*d,2*d],[2,2*b,x,z,z]]
            A=[r[1:3] for r in S]
            I=[[8,0],[0,8]]
            if not psd(mat(I,(1,A),(-1,[[F(dot(p,q),4) for q in S]for p in S]))):continue
            for aa,bb in product(range(-4,5,2),repeat=2):
                dd=(4-aa-bb)//2
                if dd%2 or aa*aa+bb*bb+2*dd*dd>16 or (aa-2*bb)%4:continue
                for i in range(-8,9):
                    if (i-dd-2*d)%4:continue
                    D=-2*i-2*bb
                    if (D-bb-2*b)%4:continue
                    V=[[0,2*aa,2*bb,2*dd,2*dd],[4,2*bb,D,i,i]]
                    B=[r[1:3] for r in V]
                    if not psd(mat(I,(1,B),(-2,A))):continue
                    # All three Gram blocks scaled by 256.
                    M=mat(I,(1,B),(2,A))
                    def gram(U,T,C,k):
                        return [[k*C[j][l]-4*dot(p,q)for l,q in enumerate(T)]for j,p in enumerate(U)]
                    if psd(block(gram(S,S,M,8),gram(S,V,A,32),gram(V,V,I,32))):
                        yield (a,b,d,x,z,aa,bb,dd,D,i)

def options(i,z):
    G=shortlist()[i][5]
    for y in product(range(-12,13,2),repeat=len(z)):
        if (4-sum(y)+sum(z))%4:continue
        if 4+sum(F(c*c,v.l) for c,v in zip(y,G))+F((4-sum(y))**2,2)>64:continue
        if len(z)==2 and any(v.m*c%8 for v,c in zip(G,y)):continue
        yield y

def setup(i,z,y,j):
    K,O,A=base(i,z,8,F(8,9))
    B=[F(x,8)for x in (2,*y,4-sum(y))]
    K.cross([(1,A),(1,B)])
    w=-2*j
    separate(K,A,B,(1+w)/2)
    U=[v-2*c-a-b for v,c,a,b in zip(K.M,K.c,A,B)]
    N=F(3,4)-2*j*j-w*w
    v=[b*(1-w)-F(1,2)*c-j*u for b,c,u in zip(B,K.c,U)]
    l=[(A,1),(B,1),(U,2),(K.c,1),(v,N)]
    K.psd(mat(K.D,(1,K.V),(1,K.A)),[(x,F(k,3))for x,k in l])
    I=[k for k,b in enumerate(K.data[5],1) if b.m%3!=0]
    if I:
        K.psd(matS(mat(K.D,(2,K.A),(1,K.V)),I),[([x[h] for h in I],F(k,4))for x,k in l])
    return K

def problems():
    assert list(plus())==[(0,0,0,4,0,4,0,0,0,0),(2,0,-1,2,1,4,0,0,-4,2)]
    for i,z in eights:
        for y in options(i,z):
            for n in (0,-1,1):
                if i in (7,72) and z==(0,) and y==(4,):continue
                if i in (7,72) and z==(2,) and y in ((-2,),(2,)) and n==-1:continue
                if i==13 and ((n==0 and y==(4,0)) or (n==-1 and y in ((2,2),(4,0),(6,-2)))):continue
                if i==17 and n==-1 and y in ((4,0),(6,-2)):continue
                yield 'ordinary columns',setup(i,z,y,F(n,4))

def run():
    if not __debug__:raise SystemExit('Enable assertions')
    data=json.loads(Path(__file__).with_suffix('.json').read_text())
    for (name,K),c in zip(problems(),data,strict=True):
        assert K.verify(c),name
    print('Ordinary columns beside four',len(data),'plus alternatives',len(list(plus())))

if __name__=='__main__':run()
