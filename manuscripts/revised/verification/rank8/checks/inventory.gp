\\ The order-seven model, No. 77. Work in successive polynomial quotients.
\\ Indices of the HI matrix are in Z/7. Equation numbers refer to
\\ Gannon, Schopieray and Yadav, On Haagerup-Izumi fusion categories.
need(b) = if(!b, error("order-seven identity failed"));
B(g,h) = A[g%7+1,h%7+1];
{orbit(g,h,v) =
  for(j=1,3,
    A[g+1,h+1]=v;
    A[h+1,g+1]=M/v;
    [g,h]=[-h%7,(g-h)%7]
  );
}
{
  a=Mod('a0,'a0^2+7*'a0-1);
  t=-(1+a)/7;
  need(t==-a/(1-a));
  u=Mod('y,'y^2-t);
  M=t^2-t; Y=t-u;
  S=-t/2+(2+a/2)*u;
  Sb=-t/2-(2+a/2)*u;
  D=a*(1-u);
  P='x^3-S*'x^2+Y*Sb*'x-M*Y;
  need(poldisc(P)==D^2 && M==Y*(t+u) && D/Y==u*(1-a));
  r=Mod('x,P);
  pd=Mod(deriv(P),P);
  s=(S-r-D/pd)/2;
  q=(S-r+D/pd)/2;
  need(r+s+q==S && r*s+s*q+q*r==Y*Sb && r*s*q==M*Y);
  need((r-s)*(s-q)*(q-r)==D);
  A=matrix(7,7,g,h,if(g==1||h==1||g==h,t+(g==1&&h==1),0));
  orbit(1,2,r); orbit(1,3,Y); orbit(1,4,M/q);
  orbit(1,5,Y); orbit(2,4,s);
  for(g=0,6,
    need(B(g,0)==t+(g==0));
    for(h=0,6,
      need(B(g,h)==B(-h,g-h));
      if(g*h && g!=h,need(B(g,h)*B(h,g)==M))
    )
  );
  need(sum(g=0,6,B(g,0))==-a);
  for(h=0,6,for(k=0,6,
    need(sum(j=0,6,B(h+j,k)*B(k,j))==(h==0)-a*(k==0))
  ));
  \\ (C), with omega = 1
  for(g=0,6,for(h=0,6,for(k=0,6,for(l=0,6,
    need(sum(j=0,6,B(j,g+h)*B(g,j+k)*B(h,j+l))
        ==B(g+l,k)*B(h+k,l)-a*(g==0&&h==0))
  ))));
  \\ (E4) is implied by (C) and (E1). Check it separately as well.
  \\ The inner sum over m is independent of g.
  for(h=0,6,for(k=0,6,for(i=0,6,
    v=vector(7,j,sum(m=0,6,B(j-1,m)*B(h+m,j-1+i)*B(i,k+m)));
    for(g=0,6,
      need(sum(l=0,6,B(l+g,h)*v[l+1])
          ==B(h-g,i-g)*(k==g)-a*(h==0)*B(i,k)-a*B(g,h)*(i==0))
    )
  )));
  print("C7: E1-E4, boundary and 2401 cubic identities verified.");
}
quit

