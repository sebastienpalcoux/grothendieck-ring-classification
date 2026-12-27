\\ Exact connection and closure. Credits and license in README.md.
\\ Exact cells of the graph with six odd vertices.
\\ The outer labels here are zero-based.
z=Mod('Z,polcyclo(7,'Z));
aa=z+z^-1; rr=1+2*(z+z^2+z^4);
xx=3+2*aa; hh=1+xx;
dd=vector(8); dd[1]=1; dd[8]=xx;
dd[4]=xx^2-xx-1; dd[5]=dd[4]-xx+1; dd[6]=(dd[5]-1)/2; dd[7]=dd[6];
dd[2]=xx*dd[6]; dd[3]=xx*dd[5]-dd[2]-dd[4];
uu=[1,xx-1,dd[5],(dd[2]+dd[3])/hh,dd[6],dd[6]];
ww=uu; cc=[0,1,0,1,1,1]; for(i=1,6,ww[i]*=hh^cc[i]);
neigh=[[0,7],[3,7],[1,2,3,4],[1,2],[1,5],[1,6]];
du(i)=if(i==5||i==6,11-i,i);
bar(x)=subst(lift(x),'Z,z^-1);
req(v)=if(!v,error("check failed"));
at(i,j,u,v)=1+((8*i+j)*6+u)*6+v;
Bcells=vector(8*8*6*6);
{setb(i,j,u,v,b)=
  my(t=at(i,j,u,v)); req(!Bcells[t]||Bcells[t]==b);
  Bcells[t]=b;}
{entry(i,j,u,v,b)=
  setb(i,j,u,v,b);setb(j,i,u,v,b);
  setb(du(i),du(j),v,u,b*ww[v+1]/ww[u+1]);
  setb(du(j),du(i),v,u,b*ww[v+1]/ww[u+1]);}
{initcells()=
  my(m,q);
  entry(0,0,0,0,-1);entry(0,7,0,0,1);entry(7,7,0,0,1/xx);
  entry(7,7,0,1,1/xx);
  entry(7,7,1,1,-1/xx);entry(3,7,1,1,1);entry(3,3,1,1,1/dd[4]);
  entry(3,3,1,2,hh*uu[2]/dd[4]);
  m=aa-1; q=9-3*aa-4*aa^2;
  entry(1,1,2,2,m);entry(1,2,2,2,m);entry(2,2,2,2,q);
  entry(1,3,2,2,1);entry(1,4,2,2,-1);
  entry(2,3,2,2,1);entry(2,4,2,2,1);
  entry(3,3,2,2,-1/dd[4]);entry(3,4,2,2,1);entry(4,4,2,2,1);
  entry(1,1,2,3,(-2-2*aa+3*aa^2)/2);
  entry(1,2,2,3,(2*aa-aa^2)/2);
  entry(2,2,2,3,(10-2*aa-5*aa^2)/2);
  entry(1,1,3,3,(-3-11*aa+8*aa^2)/7);
  entry(1,2,3,3,-m);entry(2,2,3,3,-q);
  entry(1,1,2,4,uu[3]/dd[2]);entry(1,1,2,5,uu[3]/dd[2]);
  m=(10+11*aa-15*aa^2+rr*(-2-aa+aa^2))/7;
  entry(1,1,3,4,m);entry(1,1,3,5,bar(m));
  m=(10-3*aa-8*aa^2+rr*(2-aa))/14;
  entry(1,1,4,4,m);entry(1,1,5,5,bar(m));
  entry(1,1,4,5,1/xx);entry(1,6,4,5,1);entry(6,6,4,5,-1);}
initcells();
\\ Each oriented edge of Gamma, in both sectors, numbered from 1 to 28.
{redges(p)=
  my(e=List(),i);
  for(u=1,6,for(k=1,#neigh[u],i=neigh[u][k];if(p,i=du(i));
    listput(e,[i,7+u]);listput(e,[7+u,i])));
  Vec(e);}
RE=[redges(0),redges(1)];
{edge(p,a,b)=for(k=1,28,if(RE[p+1][k]==[a,b],return(k)));error("not edge");}
{Kbuild()=
  my(K=[matrix(28,28),matrix(28,28)],q=0,b,f,g);
  for(i=0,7,for(j=0,7,for(u=0,5,for(v=0,5,
     b=Bcells[at(i,j,u,v)];if(!b,next);q++;
     f=edge(0,i,8+v);g=edge(1,8+u,j);
     K[1][f,g]=b;
     K[2][g,f]=bar(b)*dd[i+1]/(uu[u+1]*hh);
     g-=1;f+=1;
     K[2][g,f]=b*ww[v+1]/ww[u+1];
     K[1][f,g]=bar(b)*dd[j+1]*hh^cc[v+1]/ww[u+1];
  ))));req(q==58);
  K;}
Kcells=Kbuild();

DD=concat(dd,ww);
{kcheck()=
  my(P,E,G,A,B,C,k,h,l);
  for(q=1,2,
    E=RE[q];G=RE[3-q];P=Kcells[q];
    for(a=0,13,for(b=0,13,
     A=select(i->E[i][1]==a,[1..28]);
     B=select(j->G[j][2]==b,[1..28]);
     C=select(i->LM[q][1+E[i][2],1+b],A);
     B=select(j->LM[q][1+a,1+G[j][1]],B);
     req(#C==#B);
     if(!#B,next);
     h=if(a<8,1,hh^(cc[a-7]-cc[b-7]+3-2*q));
     for(i=1,#B,for(j=1,#B,
        k=sum(t=1,#C, P[C[t],B[i]]*bar(P[C[t],B[j]])*
                      DD[1+E[C[t]][2]]);
        l=DD[1+G[B[i]][1]];
        if(k!=h*(i==j)*l,print("failed ",[q,a,b,i,j,k,h*(i==j)*l]);error("unitarity"));
     ));
    )));
}

{cup(p,a,c)=
  if(a<8,1/(dd[a+1]*hh^cc[c-7]),hh^(p-1)/ww[a-7]);}
{cupcheck()=
   my(x,y,c,r,t,A,B);
   for(p=0,1,
      A=Kcells[p+1];B=Kcells[2-p];
      for(i=1,28,for(j=1,28,
        if(RE[p+1][i][1]!=RE[p+1][j][1],next);
        x=RE[p+1][i][1];y=RE[p+1][i][2];
        for(r=0,13,if(LM[p+1][y+1,r+1],
           t=sum(k=1,28,if(RE[2-p][k][2]==r&&A[i,k]&&B[k,j],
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
      for(i=1,28,for(j=1,28,
        if(RE[p+1][i][2]!=RE[p+1][j][2],next);
        x=RE[p+1][i][1];y=RE[p+1][i][2];
        for(c=0,13,if(LM[p+1][x+1,c+1],
           t=sum(k=1,28,if(RE[2-p][k][1]==c&&A[i,k]&&B[k,j],
                 cap(p,y,RE[2-p][k][2])*A[i,k]*B[k,j]));
           if(t!=(i==j)*cap(p,x,c),error("cap"));
        ));
      )));
}
\\ Fibers are numbered by 1+14*a+c.
ix(a,c)=1+14*a+c;
src(p,e,f)=ix(RE[1][e][1],RE[p+1][f][1]);
dst(p,e,f)=ix(RE[1][e][2],RE[p+1][f][2]);
{vert(p)=
  my(A=matrix(14,14));
  for(e=1,28,for(f=1,28,if(Kcells[p+1][e,f],
   A[1+RE[p+1][e][1],1+RE[2-p][f][1]]=1;
   A[1+RE[p+1][e][2],1+RE[2-p][f][2]]=1)));
  req(vecsum(vector(14,i,vecsum(A[i,])))==28);
  A;}
LM=[vert(0),vert(1)];
req(LM[1]==LM[2]~);
{idmod()=
   my(V=vector(196),A=matrix(28,28));
   for(i=0,13,V[ix(i,i)]=1);
   for(e=1,28,A[e,e]=Mat(1));
   [0,V,A,List()];}
\\ Representation F=[output sector, dimensions, arrow blocks, path basis].
\\ For the next product, stack the fibers in order of intermediate vertex.
{times(F)=
   my(p=F[1],V=F[2],A=F[3],W=vector(196),B=matrix(28,28),O=matrix(196,14),M,T,
      x,y,k,q,b,c,r,h);
   for(a=0,13,for(i=0,13,
     x=ix(a,i);
     for(c=0,13,if(LM[p+1][c+1,i+1],
       O[x,c+1]=W[x];W[x]+=V[ix(a,c)]))));
   for(e=1,28,for(g=1,28,
     M=A[e,g];if(!M,next);
     c=RE[p+1][g][1];b=RE[p+1][g][2];
     for(f=1,28,
       k=Kcells[p+1][g,f];if(!k,next);
       x=src(1-p,e,f);y=dst(1-p,e,f);
       if(!B[e,f],B[e,f]=matrix(W[y],W[x]));
       r=O[x,c+1];h=O[y,b+1];T=M*k;
       for(i=1,#T,for(j=1,#T[,i],B[e,f][h+j,r+i]=T[j,i]));
     )));
   [1-p,W,B];}
\\ Work modulo one split prime only to choose independent path columns.
aux=1000133;zz=Mod(768062,aux);
req(isprime(aux)&&zz^7==1&&zz!=1);
red(x)=subst(lift(x),'Z,zz)*Mod(1,aux);
\\ The fifth entry of each record is a column number at the previous
\\ vertex.  The vector itself is dropped before replay in characteristic zero.
{basis(G,j)=
   my(p=G[1],W=G[2],A=red(G[3]),out=vector(196,k,List()),T=List(),
      U=vector(196,k,List()),P=vector(196,k,List()),i=1,x,h,v,t,f,e,b,u,l,q,y,c);
   for(a=1,28,for(g=1,28,if(A[a,g],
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
      if(!F,T=basis(G,j);V=T[1];T=T[2];F=[p,V,matrix(28,28),T],
              V=F[2];T=F[4]);
      req(V[1..14]==vector(14,k,k==j+1));
      U=embed(G,V,T);
      for(k=1,196,if(V[k],listput(E[k],U[k])));
      \\ Compute the restrictions for a new summand using a left inverse.
      if(!D[j+1],
        L=vector(196);for(k=1,196,if(V[k],
          R=matindexrank(red(U[k]))[1];req(#R==V[k]);
          L[k]=[R,vecextract(U[k],R,[1..V[k]])^-1])));
      for(e=1,28,for(f=1,28,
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
  my(D=vector(14),G,J,sequence=[0,8,7,9,3,10,4,2,1,11,12,13,5,6],k);
  D[1]=idmod();
  \\ the identity needs a path basis, too
  D[1][4]=basis(D[1],0)[2];
  for(v=1,14,
    k=sequence[v];G=times(D[k+1]);
    J=decompose(G,D);D=J[1];
    req(J[2]==select(j->LM[1+D[k+1][1]][k+1,j+1],[0..13])));
  for(i=1,14,cycliccheck(D[i]));
  print(vector(14,i,vecsum(D[i][2])));
  print(vector(8,i,vector(8,j,D[j][2][ix(i-1,0)..ix(i-1,7)])));
  D;}

cupcheck();capcheck();kcheck();
D0=test();
\\ Additional reverse-root closure. Exchange the two sectors together.
RE=[RE[2],RE[1]]; Kcells=[Kcells[2],Kcells[1]]; LM=[LM[2],LM[1]];
D1=test();
\\ Restore LM so that the first matrix again starts in sector zero.
LM=[LM[2],LM[1]];

\\ Additional output. Multiplication by the generating arrow on the right.
print(vector(8,i,vector(6,j,LM[1][i,8+j])));
print(vector(8,i,vector(6,j,LM[2][i,8+j])));
\\ Odd duality from the multiplicities of the unit in both products.
print(vector(6,i,vector(6,j,D1[8+j][2][ix(8+i-1,0)])));
print(vector(6,i,vector(6,j,D0[8+j][2][ix(8+i-1,0)])));
print("b27 complete");
