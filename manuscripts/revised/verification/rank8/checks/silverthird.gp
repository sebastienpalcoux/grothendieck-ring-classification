\\ Run immediately after silverpair.gp. Both coproducts are specified in its bases.
D=D1;Z0=D[7];
{take(V,J,h,i,j,x)=
  my(v=V[4],t,W,N,M,b,c,r,s,L,a,o,p,q0);
  t=v[#v];
  for(k=1,#v,if(v[k][1]==ix(i,j)&&v[k][2]==x,t=v[k];break));
  req(t[1]==ix(i,j)&&t[2]==x);
  L=List();
  while(t[3],listput(L,t[3..4]);
    q0=src(anchor,t[3],t[4]);for(w=1,#v,if(v[w][1]==q0&&v[w][2]==t[5],t=v[w];break)));
  W=vector(14,n,if(n==h+1,J,0));
  for(k=1,#L,
    a=L[#L+1-k];p=a[1];o=a[2];
    N=vector(14);
    for(g=1,28,
      b=RE[2][g][1]+1;c=RE[2][g][2]+1;
      if(W[b]&&Z0[3][p,g]&&Z0[3][g,o],
        N[c]+=Z0[3][p,g]*W[b]*Z0[3][g,o]~));
    W=N);
  W;}

{coassoc(v0)=
  my(W,V,R,L,h);
  \\ ZZZ component on the root unit line.
  R=take(Z0,v0~,6,6,0,1);req(R[7]==Mat(v0));
  \\ ZZZ component on the root Z line.  The scalar c0 multiplies the cup.
  W=take(D[1],Mat(c0),6,6,6,1);
  V=vector(3,i,take(Z0,v0~,6,6,6,i));
  for(g=0,7,
    h=Z0[2][ix(6,g)];
    L=if(g==0,Mat(c0),if(g==6,v0*v0~,matrix(h,h)));
    R=W[g+1]+sum(i=1,3,if(V[i][g+1],v0[i]*V[i][g+1]));
    if(!R,req(!L),req(matsize(R)==[h,h]);req(!(L-R))));
  print("Coassociativity on both root lines");}
c0=5*r-7;s0=17-12*r;
coassoc([c0,s0,0]~);
coassoc([c0,0,s0]~);
