\\ Read after q4.gp and q2.gp. Use their exact cells, path bases and take().
\\ In the rank-twelve corner use Z0 = U_7.
Z0=D[8];
req(Z0[2][ix(7,7)]==10 && Z0[2][ix(7,0)]==1);

\\ Coordinates of a symmetric n-by-n matrix in upper triangular row order.
pair17(i,j,n)=if(i>j,pair17(j,i,n),(i-1)*n-(i-1)*i/2+j);
{kernel17()=
  my(R=matrix(10,10),K,V,W,T,B,E=List(),L,h,G,Q);
  for(j=1,10,
    Q=take(Z0,matrix(1,10,a,b,b==j),7,7,0,1);
    req(matsize(Q[8])==[10,1]);
    R[,j]=Q[8][,1]);
  req(R^3==matid(10)&&trace(R)==4);
  K=matker(R-matid(10));
  req(matsize(K)==[10,6] && R*K==K && matrank(K)==6);
  W=take(D[1],Mat(1),7,7,7,1);
  req(W[1]!=Mat(1));
  V=matrix(6,10,i,j,take(Z0,K[,i]~,7,7,7,j));
  for(g=0,11,
    h=Z0[2][ix(7,g)];
    req(h==Z0[2][ix(g,7)]);
    if(!h,next);
    T=matrix(6,6,i,j,sum(t=1,10,K[t,j]*V[i,t][g+1]));
    for(a=1,h,for(b=1,h,
      B=matrix(6,6,i,j,if(g==7,K[a,i]*K[b,j])-if(T[i,j],T[i,j][a,b]));
      L=vector(22);
      for(i=1,6,for(j=i,6,L[pair17(i,j,6)]=B[i,j]+if(j!=i,B[j,i])));
      L[22]=(g==0)-if(W[g+1],W[g+1][a,b]);
      listput(E,L))));
  E=Mat(Vec(E)~);
  req(matsize(E)==[361,22]&&matrank(E)==18);
  G=matker(E);
  req(matrank(G[19..22,])==4);
  G=G*G[19..22,]^-1;
  req(E*G==matrix(361,4)&&G[19..22,]==matid(4));
  req(matrank(G[1..21,])==4);
  G;}

\\ The first 21 rows of G*x form a symmetric 6-by-6 matrix.
\\ Every minor of size two is imposed as a quadratic in four variables.
{product17(G)=
  my(E=List(),R,L,V,H,T,Q,M);
  Q=matrix(6,6,i,j,G[pair17(i,j,6),]);
  for(i=1,5,for(j=i+1,6,for(k=1,5,for(l=k+1,6,
    R=Q[i,k]~*Q[j,l]-Q[i,l]~*Q[j,k];
    V=vector(10);
    for(a=1,4,for(b=a,4,V[pair17(a,b,4)]=R[a,b]+if(a!=b,R[b,a])));
    listput(E,V)))));
  E=Mat(Vec(E)~);
  req(matsize(E)==[225,10]&&matrank(E)==6);
  H=matker(E);
  L=matrix(4,4,i,j,H[pair17(i,4,4),j]);
  req(matrank(L)==4);
  T=H*L^-1;
  req(E*T==matrix(225,4));
  M=vector(4,k,matrix(4,4,i,j,T[pair17(i,k,4),j]));
  req(M[4]==matid(4));
  req(poldisc(charpoly(M[1],'x))!=0);
  for(k=1,4,
    req(M[k][4,]==matid(4)[k,]);
    for(l=1,4,
      req(M[k]*M[l]==M[l]*M[k]);
      req(M[k]*M[l]==sum(i=1,4,T[pair17(k,l,4),i]*M[i]))));
  print("Q17: fixed 6, system 361 by 22 rank 18, minors 225 by 10 rank 6, four commuting matrices");}
product17(kernel17());

{marks17()=
 my(B=matrix(8,8,i,j,D[8][2][ix(11+i,11+j)]+(i==j)),
    p=B[,1],q=B[,5],a=[0,1,0,0,0,0,0,1]~,b=[0,0,1,1,0,2,2,0]~);
 req(B[1,1]==B[5,5]&&B[1,1]==1&&B[1,5]==0);
 req(B==p*p~+q*q~+2*a*a~+3*b*b~+2*(a*b~+b*a~));
 req(p==[1,0,0,0,0,1,1,1]~);
 req(vector(8,i,sum(j=1,8,LM[1][i,j+12]*p[j]))==[1,1,0,0,0,2,2,3]);}
marks17();
quit

