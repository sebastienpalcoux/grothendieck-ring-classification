\\ Rank-12 other even category in the Q4 construction.
\\ Read this file directly after q4.gp, in the same process.
anchor=1;nedge=#RE[1+anchor];
{dualtest()=
  my(D=vector(20),G,J,sequence=[0,12,2,13,6,17,18,7,8,9,10,11,19,14,15,3,4,5,16,1],k);
  D[1]=idmod();
  D[1][4]=basis(D[1],0)[2];
  for(v=1,20,
    k=sequence[v];G=times(D[k+1]);
    J=decompose(G,D);D=J[1];
    req(J[2]==select(j->LM[1+D[k+1][1]][k+1,j+1],[0..19])));
  for(i=1,20,cycliccheck(D[i]));
  print(vector(20,i,vecsum(D[i][2])));
  print(vector(12,i,vector(12,j,D[j][2][ix(i-1,0)..ix(i-1,11)])));
  D;}
D=dualtest();
Z0=D[9]; X0=D[4];
\\ The maps from V to Z0 Z0 with root vector J.  Calculate only the
\\ path giving vector x at (i,j), grouped by the intermediate vertex.
{take(V,J,h,i,j,x)=
  my(v=V[4],t,W,N,M,b,c,r,s,L,a,o,p,q0);
  t=v[#v];
  for(k=1,#v,if(v[k][1]==ix(i,j)&&v[k][2]==x,t=v[k];break));
  req(t[1]==ix(i,j)&&t[2]==x);
  L=List();
  while(t[3],listput(L,t[3..4]);
    q0=src(anchor,t[3],t[4]);for(w=1,#v,if(v[w][1]==q0&&v[w][2]==t[5],t=v[w];break)));
  W=vector(20,n,if(n==h+1,J,0));
  for(k=1,#L,
    a=L[#L+1-k];p=a[1];o=a[2];
    N=vector(20);
    for(g=1,44,
      b=RE[2][g][1]+1;c=RE[2][g][2]+1;
      if(W[b]&&Z0[3][p,g]&&Z0[3][g,o],
        N[c]+=Z0[3][p,g]*W[b]*Z0[3][g,o]~));
    W=N);
  W;}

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
\\ Pull a root covector back along the reversed path to get a block
\\ of the map U V U -> V, with U=Z0, V=X0.
rv(e)=if(e%2,e+1,e-1);
kron(A,B)=matconcat(apply(t->t*B,A));
{pback(U,V,l,s)=
  my(v=V[4],t,L=List(),W,N,M,b,c,r,d,o,p,R,S,F=Mat(1),q0,aj);
  for(k=1,#v,if(v[k][1]==ix(8,l),t=v[k];break));
  req(t[1]==ix(8,l));
  while(t[3],listput(L,t[3..4]);
    q0=src(anchor,t[3],t[4]);for(w=1,#v,if(v[w][1]==q0&&v[w][2]==t[5],t=v[w];break)));
  W=matrix(20,20);
  W[9,s+1]=Mat(1);
  for(k=1,#L,
    aj=L[#L+1-k];p=rv(aj[1]);o=rv(aj[2]);
    F=F*V[3][p,o];
    N=matrix(20,20);
    for(g=1,44,
      b=RE[2][g][1]+1;c=RE[2][g][2]+1;
      if(!U[3][p,g],next);
      for(h=1,44,
       if(!U[3][h,o]||!V[3][g,h],next);
       r=RE[2][h][1]+1;d=RE[2][h][2]+1;
       if(!W[c,d],next);
       N[b,r]+=W[c,d]*kron(U[3][p,g],kron(V[3][g,h],U[3][h,o]))));
    W=N);
  req(F[1,1]);
  vector(12,i,W[9,i]/F[1,1]);}

{comm()=
  my(B=take(Z0,v0~,8,4,3,1),g,h,l,f,u);
  for(i=1,2,
    l=5+i;
    req(X0[2][ix(8,l)]==1&&Z0[2][ix(l,3)]==1);
    g=pback(Z0,X0,l,13-l);
    f=g[5]*kron(Mat(v0),B[l+1]);
    req(matsize(f)==[1,1]);
    u+=(-1)^(i-1)*f[1,1]);
  req(u%P2==(1-5*r)/81*'x+(9-3*r)/32);
  print("Nonzero commutator on the path 0,8,4,3");}
comm();
\\ The two rectangular induction matrices at the end of the tube section.
{marks()=
 my(H=[1,0,0,0,0,0;0,1,1,0,0,0;1,1,1,0,0,0;0,1,0,1,1,0;
       0,0,0,1,0,0;1,2,1,1,1,1;0,2,1,0,1,2;0,1,0,0,1,0],
    B=matrix(8,8,i,j,D[9][2][ix(11+i,11+j)]+(i==j)),
    G=matrix(12,12,i,j,D[9][2][ix(i-1,j-1)]+(i==j)),
    u=[0,-1,1,0,1,0]~,E,P,R,L,W);
 req(H*H~==B&&matrank(H)==5&&!(H*u));
 req(vector(8,i,sum(j=1,8,D4[i][2][ix(0,i-1)]*LM[1][i,j+12]*B[j,1]))==[1,1,1,1,0,1,2,1]);
 W=vector(12,i,sum(j=1,2,sum(k=1,2,D[i][2][ix(7+6*j,7+6*k)])));
 req(W==[2,2,1,1,1,1,8,8,4,4,4,4]);
 E=[1,2,3,4];P=vecextract(G,[1..12],E);
 req(matrank(G)==6&&vecextract(P,E,[1..4])==matid(4));
 R=G-P*P~;req(vecextract(R,[9,11],[9,11])==matid(2));
 print("Marked induction: rank six, both rectangular factorizations");}
marks();
print("Q2 ok");
quit
