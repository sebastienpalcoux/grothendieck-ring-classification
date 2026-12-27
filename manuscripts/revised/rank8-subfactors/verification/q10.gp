\\ In the second even corner of q4.gp take Z0 = U_8.
Z0=D[9];
\\ A quadratic extension is used only for representing the coproduct.
s0=(93-21*r)/32;
P2='x^2+s0*'x+(2127+186*r)/256;
c0=(48-3*r)/16;
v0=['x+s0,-'x,c0]~;
req(s0^2-4*(2127+186*r)/256==(-19650-6882*r)/1024);
{coassoc()=
  my(W,V,R,L,h);
  \\ ZZZ component on the root unit line.
  R=take(Z0,v0~,8,8,0,1);req(R[9]==Mat(v0));
  \\ ZZZ component on the root Z line.  The scalar c0 multiplies the cup.
  W=take(D[1],Mat(c0),8,8,8,1);
  V=vector(3,i,take(Z0,v0~,8,8,8,i));
  for(g=0,11,
    h=Z0[2][ix(8,g)];
    L=if(g==0,Mat(c0),if(g==8,v0*v0~,matrix(h,h)));
    R=W[g+1]+sum(i=1,3,if(V[i][g+1],v0[i]*V[i][g+1]));
    if(!R,req(!L),req(matsize(R)==[h,h]);req(!apply(a->a%P2,L-R))));
  print("Coassociativity on both root lines");}
coassoc();
\\ Normalize the root cup to one and replace products u_i u_j
\\ by indeterminates. Check rank and parametrization of the solution line.
{linecheck()=
 my(W=take(D[1],Mat(1),8,8,8,1),
   V=matrix(3,3,i,j,take(Z0,matrix(1,3,k,l,l==i),8,8,8,j)),
   B,C,E=List(),h,R,P,H);
 for(g=0,11,
    h=Z0[2][ix(8,g)];
    for(i=1,h,for(j=1,h,
      B=matrix(3,3,l,m,if(g==8,(l==i)*(m==j))-if(V[l,m][g+1],V[l,m][g+1][i,j]));
      C=[B[1,1],B[1,2]+B[2,1],B[1,3]+B[3,1],B[2,2],B[2,3]+B[3,2],B[3,3],
          (g==0)-if(W[g+1],W[g+1][i,j])];
      listput(E,C))));
 R=Mat(Vec(E)~);req(matsize(R)==[51,7]&&matrank(R)==5&&matrank(R[,1..6])==5);
 H=apply(a->a%P2,v0*v0~/c0);
 P=[H[1,1],H[1,2],H[1,3],H[2,2],H[2,3],H[3,3],1]~;
 req(!(R*P)&&P[5]==-'x&&P[6]==c0&&P[4]*P[6]-P[5]^2==-P2);}
linecheck();

T7=apply(w->w%P2,traces7(8,3,9,6,7,v0,c0));
req(T7[1]==(3663*r-1841013)/262144 && T7[1]!=0 && 2*T7[2]==3*T7[1]);
print("Q10R: trace check on 7 and 14 dimensions, ratio 3/2");
