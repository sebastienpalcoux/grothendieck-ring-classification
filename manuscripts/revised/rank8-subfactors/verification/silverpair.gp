\\ Exact connection and closure. Credits and license in README.md.
\\ Rank eight at index 4+sqrt(2), two graphs on 8+6 vertices.
P0='Z^4+6*'Z^2+16;
z=Mod('Z/2,P0);
r=2*(z+1/z);
bar(b)=subst(lift(b),'Z,2/z);
req(v)=if(!v,error("check failed"));
req(polisirreducible(P0)&&r^2==2&&bar(r)==r);
hh=4+r;
tt=[1,2+r,5+4*r,3+2*r,3+2*r,2+r];
U0=[[0],[5],[0,1],[2],[1,2],[3,4,5],[2,3],[2,4]];
U1=[[0],[0,1],[3,5],[4,5],[2],[2],[1,2],[2,3,4]];
d0(q)=[0,1,2,3,4,5,7,6][q+1];
du(q)=[0,1,3,2,5,4,6,7][q+1];
dd=vector(8,q,sum(i=1,#U0[q],tt[1+U0[q][i]]));
ff=vector(8,q,sum(i=1,#U1[q],tt[1+U1[q][i]]));
{redges(U)=
 my(e=List());
 for(a=1,#U, for(b=1,#U[a],listput(e,[a-1,8+U[a][b]]);listput(e,[8+U[a][b],a-1])));
 Vec(e);}
RE=[redges(vector(8,i,U0[d0(i-1)+1])),redges(U1)];
edge(p,a,b)={for(k=1,#RE[p+1],if(RE[p+1][k]==[a,b],return(k)));error("no edge ",[p,a,b])};
\\ Non-unit parameters of the edge metrics. Indices are zero based.
WU=vector(4,k,matrix(8,6,i,j,1));
WU[1][2,6]=r+3;
WU[1][6,4]=-1+2*r;
WU[1][6,5]=r+3;
WU[2][6,5]=1+r;
WU[3][2,1]=3-r;
WU[3][3,6]=2+3*r;
WU[3][4,6]=4-r;
WU[3][7,2]=-7+7*r;
WU[3][8,3]=-1+2*r;
WU[4][2,1]=3-r;
WU[4][3,6]=r+2;
WU[4][4,6]=r;
WU[4][7,2]=-7+7*r;
WU[4][8,3]=-1+2*r;
WR=[matrix(14,14),matrix(14,14)];WL=[matrix(14,14),matrix(14,14)];
{metric()=
 my(p,i,j,q,k,w,h,g,u);
 for(p=0,7,for(k=1,#U0[p+1],
   i=U0[p+1][k];
   w=WU[1][p+1,i+1];h=WU[2][p+1,i+1];
   WR[1][d0(p)+1,i+9]=h;WR[1][i+9,d0(p)+1]=dd[p+1]*tt[i+1]/h;
   WL[1][p+1,i+9]=w;WL[2][i+9,p+1]=hh*dd[p+1]*tt[i+1]/w;
 ));
 for(q=0,7,for(k=1,#U1[q+1],
   i=U1[q+1][k];j=du(q);
   g=WU[3][q+1,i+1];u=WU[4][q+1,i+1];
   WR[2][i+9,q+1]=g;WR[2][q+1,i+9]=hh*ff[q+1]*tt[i+1]/g;
   WL[1][i+9,j+1]=u;WL[2][j+1,i+9]=ff[j+1]*tt[i+1]/u;
 ));}
metric();
LM=vector(2,p,matrix(14,14,i,j,WL[p][i,j]!=0));
req(LM[1]==LM[2]~&&vecsum(vector(14,i,vecsum(LM[1][i,])))==28);
Kcells=[matrix(28,28),matrix(28,28)];
{cell(p,q,i,j,b)=
 my(e=edge(0,p,8+j),f=edge(1,8+i,q),g=edge(0,8+j,p),h=edge(1,q,8+i),
    a=bar(b)*WU[2][d0(p)+1,j+1]*WU[4][du(q)+1,j+1]/(tt[j+1]*WU[1][p+1,i+1]*WU[3][q+1,i+1]));
 req(b&& !Kcells[1][e,f] && LM[1][p+1,i+9] && LM[1][j+9,q+1]);
 Kcells[1][e,f]=b;Kcells[2][h,g]=b*tt[j+1]/(hh*tt[i+1]);
 Kcells[1][g,h]=a*ff[q+1];Kcells[2][f,e]=a*dd[p+1];}
cell(0,0,0,0,(1));
cell(0,1,0,0,(1));
cell(1,2,5,5,(r+3));
cell(1,3,5,5,(-1+2*r));
cell(2,0,0,0,(1));
cell(2,1,0,0,(-3/7+r/7));
cell(2,1,0,1,(10/7-r/7));
cell(2,1,1,0,(r/7+4/7));
cell(2,1,1,1,(3/7-r/7));
cell(2,6,1,1,(1));
cell(3,4,2,2,(1));
cell(3,5,2,2,(1));
cell(3,6,2,2,(1));
cell(3,7,2,2,(1));
cell(4,1,1,1,(1));
cell(4,4,2,2,(1));
cell(4,5,2,2,(1));
cell(4,6,1,1,(7-5*r));
cell(4,6,1,2,(-28+21*r));
cell(4,6,2,1,(2-r));
cell(4,6,2,2,(-7+5*r));
cell(4,7,2,2,(-1));
cell(5,2,3,4,(-1+r));
cell(5,2,3,5,(1));
cell(5,2,5,4,(r));
cell(5,2,5,5,(-1));
cell(5,3,4,3,(1));
cell(5,3,4,5,(1));
cell(5,3,5,3,(-r));
cell(5,3,5,5,(-1+r));
cell(5,7,3,3,(1));
cell(5,7,3,4,(2-r));
cell(5,7,4,3,(r));
cell(5,7,4,4,(-1));
cell(6,2,3,4,(1));
cell(6,4,2,2,(1));
cell(6,5,2,2,(1)*z^(2));
cell(6,6,2,2,(-1)*z^(1));
cell(6,7,2,2,(1-r/2)*z^(1));
cell(6,7,2,4,(2-r/2));
cell(6,7,3,2,(r/2)*z^(1));
cell(6,7,3,4,(-1+r/2));
cell(7,3,4,3,(1));
cell(7,4,2,2,(1));
cell(7,5,2,2,(1)*z^(-2));
cell(7,6,2,2,(-1)*z^(-1));
cell(7,7,2,2,(1-r/2)*z^(-1));
cell(7,7,2,3,(2-r/2));
cell(7,7,4,2,(r/2)*z^(-1));
cell(7,7,4,3,(-1+r/2));
{kcheck()=
  my(q,E,G,A,B,C,m,P,k,l);
  for(q=1,2,
    E=RE[q];G=RE[3-q];P=Kcells[q];
    req(vecsum(vector(#E,e,sum(f=1,#G,P[e,f]!=0)))==100);
    for(a=0,13,for(b=0,13,
     A=select(i->E[i][1]==a,[1..#E]);B=select(j->G[j][2]==b,[1..#G]);
     C=select(i->LM[q][1+E[i][2],1+b],A);
     B=select(j->LM[q][1+a,1+G[j][1]],B);
     req(#C==#B);
     for(i=1,#B,for(j=1,#B,
       k=sum(t=1,#C,P[C[t],B[i]]*bar(P[C[t],B[j]])*
                    WR[q][a+1,E[C[t]][2]+1]*WL[q][E[C[t]][2]+1,b+1]);
       l=G[B[i]][1];
       if(k!=(i==j)*WL[q][a+1,l+1]*WR[3-q][l+1,b+1],error("metrics ",[q,a,b,i,j,k]));
     ));
    )));
}
cup(p,a,c)=if(a>=8,1/tt[a-7],if(p,hh/ff[a+1],1/dd[a+1]));
{cupcheck()=
   my(x,y,c,r,t,A,B);
   for(p=0,1,
      A=Kcells[p+1];B=Kcells[2-p];
      for(i=1,#RE[p+1],for(j=1,#RE[p+1],
        if(RE[p+1][i][1]!=RE[p+1][j][1],next);
        x=RE[p+1][i][1];y=RE[p+1][i][2];
        for(r=0,13,if(LM[p+1][y+1,r+1],
           t=sum(k=1,#RE[2-p],if(RE[2-p][k][2]==r&&A[i,k]&&B[k,j],
                 cup(p,x,RE[2-p][k][1])*A[i,k]*B[k,j]));
           if(t!=(i==j)*cup(p,y,r),print([p,i,j,r,t,(i==j)*cup(p,y,r)]);error("cup"));
        ));
      )));
}

cap(p,a,c)=1/cup(1-p,c,a);
{capcheck()=
   my(x,y,c,r,t,A,B);
   for(p=0,1,
      A=Kcells[p+1];B=Kcells[2-p];
      for(i=1,#RE[p+1],for(j=1,#RE[p+1],
        if(RE[p+1][i][2]!=RE[p+1][j][2],next);
        x=RE[p+1][i][1];y=RE[p+1][i][2];
        for(c=0,13,if(LM[p+1][x+1,c+1],
           t=sum(k=1,#RE[2-p],if(RE[2-p][k][1]==c&&A[i,k]&&B[k,j],
                 cap(p,y,RE[2-p][k][2])*A[i,k]*B[k,j]));
           if(t!=(i==j)*cap(p,x,c),error("cap"));
        ));
      )));
}
\\ Fibers are numbered by 1+14*a+c.
anchor=0;nedge=#RE[1+anchor];
ix(a,c)=1+14*a+c;
src(p,e,f)=ix(RE[1+anchor][e][1],RE[p+1][f][1]);
dst(p,e,f)=ix(RE[1+anchor][e][2],RE[p+1][f][2]);
{idmod()=
   my(V=vector(196),A=matrix(nedge,nedge));
   for(i=0,13,V[ix(i,i)]=1);
   for(e=1,nedge,A[e,e]=Mat(1));
   [anchor,V,A,List()];}
\\ Representation F=[output sector, dimensions, arrow blocks, path basis].
\\ For the next product, stack the fibers in order of intermediate vertex.
{times(F)=
   my(p=F[1],V=F[2],A=F[3],W=vector(196),B=matrix(nedge,#RE[2-p]),O=matrix(196,14),M,T,
      x,y,k,q,b,c,r,h);
   for(a=0,13,for(i=0,13,
     x=ix(a,i);
     for(c=0,13,if(LM[p+1][c+1,i+1],
       O[x,c+1]=W[x];W[x]+=V[ix(a,c)]))));
   for(e=1,nedge,for(g=1,#RE[1+p],
     M=A[e,g];if(!M,next);
     c=RE[p+1][g][1];b=RE[p+1][g][2];
     for(f=1,#RE[2-p],
       k=Kcells[p+1][g,f];if(!k,next);
       x=src(1-p,e,f);y=dst(1-p,e,f);
       if(!B[e,f],B[e,f]=matrix(W[y],W[x]));
       r=O[x,c+1];h=O[y,b+1];T=M*k;
       for(i=1,#T,for(j=1,#T[,i],B[e,f][h+j,r+i]=T[j,i]));
     )));
   [1-p,W,B];}
\\ Work modulo one split prime only to choose independent path columns.
aux=1000183;zz=Mod(450569,aux);
req(isprime(aux)&&subst(P0,'Z,zz)==0);
red(x)=subst(lift(x),'Z,zz)*Mod(1,aux);
\\ The fifth entry of each record is a column number at the previous
\\ vertex.  The vector itself is dropped before replay in characteristic zero.
{basis(G,j)=
   my(p=G[1],W=G[2],A=red(G[3]),out=vector(196,k,List()),T=List(),
      U=vector(196,k,List()),P=vector(196,k,List()),i=1,x,h,v,t,f,e,b,u,l,q,y,c);
   for(a=1,nedge,for(g=1,#RE[1+p],if(A[a,g],
      listput(out[src(p,a,g)],[a,g,dst(p,a,g)]))));
   req(W[j+1]==1);
   listput(T,[j+1,1,0,0,0,[Mod(1,aux)]~]);
   listput(U[j+1],T[1][6]);listput(P[j+1],1);
   while(i<=#T,
      v=T[i][6];x=T[i][1];t=T[i][2];
      for(k=1,#out[x],
         h=out[x][k];e=h[1];f=h[2];y=h[3];
         if(#P[y]==W[y],next);
         u=A[e,f]*v; b=u;
         for(l=1,#P[y],
            c=b[P[y][l]];if(c,b-=c*U[y][l]));
         q=0;for(l=1,#b,if(b[l],q=l;break));
         if(q,
            listput(P[y],q);listput(U[y],b/b[q]);
            listput(T,[y,#P[y],e,f,t,u])));
      i++);
   [vector(196,a,#P[a]),vector(#T,k,T[k][1..5])];}
\\ Evaluate the recorded paths, with no row operations on these vectors.
{embed(G,V,T)=
   my(U=vector(196,k,if(V[k],matrix(G[2][k],V[k]))),A=G[3],s=G[1],x,y,r,e,f,w);
   U[T[1][1]]=Mat(1);
   for(i=2,#T,
     r=T[i];y=r[1];e=r[3];f=r[4];x=src(s,e,f);
     w=A[e,f]*U[x][,r[5]];U[y][,r[2]]=w);
   U;}
\\ For every root coordinate build a cyclic subrepresentation.
\\ An old coordinate must give the identical matrices in the same path basis.
{decompose(G,D)=
   my(p=G[1],W=G[2],B=G[3],E=vector(196,k,List()),J=List(),F,T,U,V,L,R,b,x,y,Q,
      Y);
   for(j=0,13,if(W[j+1],
      req(W[j+1]==1);listput(J,j);
      F=D[j+1];if(F,req(F[1]==p));
      if(!F,T=basis(G,j);V=T[1];T=T[2];F=[p,V,matrix(nedge,#RE[p+1]),T],
              V=F[2];T=F[4]);
      req(V[1..14]==vector(14,k,k==j+1));
      U=embed(G,V,T);
      for(k=1,196,if(V[k],listput(E[k],U[k])));
      \\ Compute the restrictions for a new summand using a left inverse.
      if(!D[j+1],
        L=vector(196);for(k=1,196,if(V[k],
          R=matindexrank(red(U[k]))[1];req(#R==V[k]);
          L[k]=[R,vecextract(U[k],R,[1..V[k]])^-1])));
      for(e=1,nedge,for(f=1,#RE[p+1],
        x=src(p,e,f);y=dst(p,e,f);if(!V[x],next);
        b=B[e,f];
        if(!b,req(!F[3][e,f]);next);
        Y=b*U[x];
        if(!Y,req(!F[3][e,f]);next);
        req(V[y]);
        if(!D[j+1],
           F[3][e,f]=L[y][2]*vecextract(Y,L[y][1],[1..V[x]]));
        if(U[y]*F[3][e,f]!=Y,error("intertwiner ",[j,e,f]));
      ));
      D[j+1]=F));
   \\ Check spanning and independence. Nonzero determinant after
   \\ specialization proves nonzero determinant over the number field.
   for(k=1,196,if(W[k],Q=matconcat(Vec(E[k]));req(#Q==W[k]&&matrank(red(Q))==W[k]),req(!#E[k])));
   [D,Vec(J)];}
\\ Confirm generation by path vectors in the final bases, including the unit.
{cycliccheck(F)=
   my(p=F[1],V=F[2],T=F[4],N=vector(196),x,y,r,e,f);
   req(T[1][1]<=14 && T[1][2]==1);
   N[T[1][1]]=1;
   for(i=2,#T,
     r=T[i];y=r[1];e=r[3];f=r[4];x=src(p,e,f);
     req(dst(p,e,f)==y&&r[5]>=1&&r[5]<=N[x]);
     N[y]++;req(N[y]==r[2]);
     req(F[3][e,f][,r[5]]==vectorv(V[y],s,s==r[2])));
   req(N==V);}
{test()=
  my(D=vector(14),G,J,sequence=[0,8,2,9,4,10,3,6,7,11,12,5,13,1],k);
  if(anchor,sequence=[0,8,1,9,6,10,4,5,7,11,12,2,3,13]);
  D[1]=idmod();
  D[1][4]=basis(D[1],0)[2];
  for(v=1,14,
    k=sequence[v];G=times(D[k+1]);
    J=decompose(G,D);D=J[1];
    req(J[2]==select(j->LM[1+D[k+1][1]][k+1,j+1],[0..13])));
  for(i=1,14,cycliccheck(D[sequence[i]+1]));
  print(vector(14,i,vecsum(D[i][2])));
  print(vector(8,i,vector(8,j,D[j][2][ix(i-1,0)..ix(i-1,7)])));
  D;}
cupcheck();capcheck();kcheck();print("biunitary");
D0=test();
anchor=1;
D1=test();


\\ Additional output. Multiplication by the generating arrow on the right.
print(vector(8,i,vector(6,j,LM[1][i,8+j])));
print(vector(8,i,vector(6,j,LM[2][i,8+j])));
\\ Odd duality from the multiplicities of the unit in both products.
print(vector(6,i,vector(6,j,D1[8+j][2][ix(8+i-1,0)])));
print(vector(6,i,vector(6,j,D0[8+j][2][ix(8+i-1,0)])));
print("silverpair complete");
