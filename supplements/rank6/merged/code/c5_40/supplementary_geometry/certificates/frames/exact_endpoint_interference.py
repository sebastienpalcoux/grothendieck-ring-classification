"""Exact interference reversal at the forced endpoint angles.

Each endpoint bridge quadrant has two scalar paths multiplying unit
quaternions.  Their squared magnitudes sum to one.  Relative to charge
zero, the normalized interference product changes by exactly -1 at
every nonzero charge.  This proves h_k-2/9=-(h_0-2/9) without assuming
any numerically chosen real bridge phases.
"""
import exact_mixed_endpoint_coefficient as m

E,K=m.E,m.K
one,zero=E.one,E.zero
lift,mat,trace,eq,swap=m.lift,m.mat,m.trace,m.eq,m.root_swap
z,q,r,omega=m.z,m.q,m.sqrt5,m.omega
data=m.data


def model(kappa,phases,family):
    I=m.I
    H=mat(lambda i,j:phases[j]if(i+j)%5==0 else zero)
    C=H*(m.F*lift(kappa))**2
    def spectral(a):
        P=I
        for b in(-3,3,-10,10):
            if a!=b:P=(P*(C-I*lift(z**b)))*lift(K.one/(z**a-z**b))
        return P
    rich=spectral(family);poor=spectral(-family)
    assert trace(rich)==E(2)and trace(poor)==one
    hs=[(H*m.diagonal(-k))*lift(q**((-3*k*k)%5))for k in range(5)]
    hi=[(m.diagonal(k)*H)*lift(q**((3*k*k)%5))for k in range(5)]
    Qs=[]
    for k,h in enumerate(hs):
        out=1 if k==0 else 2 if k in(1,4)else 3
        blocks=[(n,L)for n,L in data['channels'][out]if family in L]
        vals=[]
        for _,L in blocks[:2]:
            ov=data['overlaps'](L,-1 if out==1 else 1)
            vals.append(z**(2*family)*sum((z**a*ov[family,a]for a in data['all_exponents']),K.zero))
        a,b=vals
        Q=(rich*h*rich-rich*lift(a))*lift(K.one/(b-a))
        assert eq(Q*Q,Q)and trace(Q)==one
        Qs.append(Q)
    basis=[rich,*Qs[:3]]
    cc=m.solve([[trace(a*b)for b in basis]for a in basis],
               [zero,lift(K.one/r),lift(-K.one/r),lift(-K.one/r)])
    Z=sum((a*c for a,c in zip(basis,cc)),rich*zero)
    assert eq(Z*Z,rich)
    rho=[trace(poor*h0*rich*h)for h0,h in zip(hi,hs)]
    return dict(rich=rich,poor=poor,Z=Z,hs=hs,hi=hi,rho=rho)


emodel=dict(rich=m.Pe,poor=m.Pc,Z=m.Z,hs=m.hs,hi=m.hinv,rho=m.rho)
# With the corresponding root ordering, changing kappa to its conjugate
# sends (u,v) to (v^{-1},u).  Its root-swapped partner is (v,u^{-1}).
# Thus both scalar types and both roots lie in the same quadratic field.
cmodel=model(omega**2,[one,one/m.v,m.u,one/m.u,m.v],-10)
assert cmodel['rho']==emodel['rho']
rho=emodel['rho']


def path(model,sign,reverse=False):
    R=(model['rich']+model['Z']*E(sign))*lift(K.one/2)
    source,target=(R,model['poor'])if reverse else(model['poor'],R)
    hs,hi=model['hs'],model['hi']
    norm0=trace(source*hi[0]*target*hs[0])
    ratio=[trace(source*hi[0]*target*h)/norm0 for h in hs]
    ratio_bar=[trace(source*h0*target*hs[0])/norm0 for h0 in hi]
    norms=[trace(source*h0*target*h)/rr for h0,h,rr in zip(hi,hs,rho)]
    return ratio,ratio_bar,norms


ep=path(emodel,1);em=path(emodel,-1)
cp=path(cmodel,1,True);cm=path(cmodel,-1,True)
t2=lift((K.one-K.one/r)/2);b2=one-t2
assert ep[2]==[t2,b2,b2,b2,b2]
assert cm[2]==[b2,t2,t2,t2,t2]
assert em[2]==[b2,t2,t2,t2,t2]
assert cp[2]==[t2,b2,b2,b2,b2]
for k in range(1,5):
    assert ep[0][k]*cm[1][k]*rho[0]/rho[k]==-one
    assert swap(em[0][k])*cp[1][k]*rho[0]/rho[k]==-one
# Root-swapping these two identities gives the other two quadrants.
print('Both independent endpoint quadrants have path norm sum1.')
print('Every nonzero charge reverses the normalized interference product exactly.')
print('Therefore all endpoint mixed overlaps satisfy h_k-2/9=-(h_0-2/9).')
