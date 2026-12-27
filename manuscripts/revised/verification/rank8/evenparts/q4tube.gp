\\ Run after the companion's verification/q4.gp.
\\ D4 lives in sector zero. The connection calculation ends in sector one.
\\ Both ends of the path below must use RE[1], independently of anchor.
src0(e,f)=ix(RE[1][e][1],RE[1][f][1]);
\\ An entry of a map on simples is always in the basis fixed by its root row.
primeT=1000039;rtT=Mod(57980,primeT);ohm=Mod(146730,primeT);
req(isprime(primeT)&&subst(P0,'Z,rtT)==0&&ohm^2+ohm+1==0);
reT(X)=subst(lift(X),'Z,rtT)*Mod(1,primeT);
mT=vector(8,j,reT(D4[j][3]));
dT=reT(dd);
N(a,b,c)=D4[b+1][2][ix(a,c)];
\\ Each of the four numbers in [a,u,s,t] denotes respectively
\\ a wrapping simple, a channel and the input and output multiplicities.
{tubes(i,j)=
 my(L=List());
 for(a=0,7,for(u=0,7,for(s=1,N(i,a,u),for(t=1,N(a,j,u),
     listput(L,[a,u,s,t])))));
 Vec(L);}
\\ Positions 1 to #basis on each of the two possible parenthesizations.
{locT(a,b,c,d)=
 my(O=vector(8),K=vector(8),x=0,y=0);
 for(u=0,7,
    O[u+1]=x;K[u+1]=y;
    x+=N(a,b,u)*N(u,c,d);y+=N(b,c,u)*N(a,u,d));
 req(x==y);[x,O,K];}
\\ Path to basis vector h at (i,d) of D4[n+1].
{pathT(n,i,d,h)=
 my(W=D4[n+1][4],L=List(),k=ix(i,d),u=h,t);
 while(1,
   t=0;for(j=1,#W,if(W[j][1]==k&&W[j][2]==u,t=W[j];break));
   req(t);if(!t[3],break);
   listput(L,t[3..4]);k=src0(t[3],t[4]);u=t[5]);
 Vecrev(Vec(L));}
\\ Carry the root coordinate m in (a b)(0,n) along a path in D4[n+1].
\\ The result is one column of the change of parenthesization matrix.
{colT(a,b,i,d,n,m,L)=
 my(W=vector(20),V,s,t,x,y,H=List(),u,v);
 W[a+1]=matrix(1,N(a,b,n),j,k,k==m);
 for(j=1,#L,
   V=vector(20);s=L[j][1];t=L[j][2];
   for(k=1,34,
     x=RE[1][k][1]+1;
     if(!W[x]||!mT[a+1][s,k]||!mT[b+1][k,t],next);
     y=RE[1][k][2]+1;
     V[y]+=mT[a+1][s,k]*W[x]*mT[b+1][k,t]~);
   W=V);
 for(k=0,7,for(u=1,N(i,a,k),for(v=1,N(k,b,d),
    listput(H,if(W[k+1],W[k+1][u,v],0)))));
 Vec(H);}
recCache=Map();
{recT(a,b,i,d)=
 my(key=[a,b,i,d],val,S=List(),H,L);
 if(mapisdefined(recCache,key,&val),return(val));
 for(n=0,7,if(N(a,b,n),
    L=vector(N(i,n,d),h,pathT(n,i,d,h));
    for(m=1,N(a,b,n),for(h=1,#L,
       listput(S,colT(a,b,i,d,n,m,L[h]))))));
 req(#S&&#S[1]==#S);
 H=Mat(Vec(S)~)~*Mod(1,primeT);
 val=[H,H^-1];mapput(recCache,key,val);val;}
\\ T and the auxiliary tube U have only one nonzero wrapping label
\\ and all their nonzero channels have multiplicity one on both sides.
\\ Left multiplication in the space of tubes from l to 1.
{leftT(a,coeff,l)=
 my(B=tubes(1,l),L=matrix(#B,#B),O,P,V,W,T,G,H,Z,F,I,b,n,m,t,c,h,k,d);
 for(b=0,7,for(d=0,7,
   O=locT(1,a,b,d);P=locT(a,1,b,d);V=locT(a,b,l,d);
   if(!O[1]||!V[1],next);
   req(O[1]==P[1]);
   T=matrix(P[1],O[1]);
   for(k=0,7,if(coeff[k+1],
      req(N(1,a,k)==1&&N(a,1,k)==1);
      for(u=1,N(k,b,d),T[P[2][k+1]+u,O[2][k+1]+u]=coeff[k+1])));
   if(!T,next);
   W=recT(1,b,a,d)[2]*T*recT(a,b,1,d)[1];
   H=recT(b,l,a,d)[1];
   for(g=1,#B,if(B[g][1]==b,
      n=B[g][2];m=B[g][3];t=B[g][4];
      for(f=1,#B,if(B[f][2]==d,
        c=B[f][1];h=B[f][3];k=B[f][4];
        L[f,g]+=sum(q=1,N(a,b,c),sum(u=1,N(a,n,d),
           H[V[2][c+1]+(q-1)*N(c,l,d)+k,V[3][n+1]+(t-1)*N(a,n,d)+u]*
           W[P[3][n+1]+(m-1)*N(a,n,d)+u,O[3][c+1]+(q-1)*N(1,c,d)+h])));
      )));
 ));L;}
\\ The right multiplier H is supplied by the character of the 1,1
\\ corner, in tube order. Only the label l from that character is used.
{rightT(chi,l)=
 my(B=tubes(1,l),E=tubes(1,1),L=matrix(#B,#B),O,P,V,T,H,W,a,n,m,t,c,h,k);
 for(a=0,7,for(d=0,7,
   O=locT(1,a,1,d);P=locT(a,l,1,d);V=locT(a,1,l,d);
   if(!O[1]||!P[1],next);
   req(P[1]==V[1]);
   T=matrix(V[1],P[1]);
   for(j=1,#E,if(E[j][1]==l,
      n=E[j][2];m=E[j][3];t=E[j][4];
      for(u=1,N(a,n,d),
          T[V[3][n+1]+(m-1)*N(a,n,d)+u,P[3][n+1]+(t-1)*N(a,n,d)+u]=
              chi[j]*dT[2]/dT[1+n])));
   if(!T,next);
   H=recT(1,l,a,d)[1]*T*recT(l,1,a,d)[2];
   W=recT(a,1,1,d)[1];
   for(g=1,#B,if(B[g][1]==a,
      n=B[g][2];m=B[g][3];t=B[g][4];
      for(f=1,#B,if(B[f][2]==d,
        c=B[f][1];h=B[f][3];k=B[f][4];
        L[f,g]+=sum(q=1,N(a,1,c),sum(u=1,N(n,1,d),
           H[V[2][c+1]+(q-1)*N(c,l,d)+k,P[2][n+1]+(t-1)*N(n,1,d)+u]*
           W[O[2][n+1]+(m-1)*N(n,1,d)+u,O[3][c+1]+(q-1)*N(1,c,d)+h])));
      )));
 ));L;}
twT(l)=leftT(1,[1,1,0,0,0,1,0,0],l);
auxT(l)=leftT(2,[0,0,0,1,0,0,2,0],l);
eigT=[143693,823818,830144];
{spanT(H,M)=
 my(R=matindexrank(H)[1],Y=M*H,T);
 req(#R==#H);
 T=vecextract(H,R,[1..#H])^-1*vecextract(Y,R,[1..#H]);
 req(H*T==Y);T;}
{tubeChars()=
 my(T=twT(1)~,U=auxT(1)~,H=matker(T-ohm*matid(55)),Y,C);
 req(#H==3);Y=spanT(H,U);
 C=vector(3,k,H*matker(Y-eigT[k]*matid(3)));
 for(k=1,3,req(#C[k]==1&&C[k][1,1]);C[k]=C[k][,1]/C[k][1,1]);
 C;}
testCh=tubeChars();
{centerT()=
 my(Dim=[0,1,1,1,0,4,5,4],Q=matrix(3,3),T,U,H,Y,L,A,v);
 for(l=0,7,
   T=twT(l);req(#T==[9,55,46,46,46,239,248,276][l+1]);H=matker(T-ohm*matid(#T));
   req(#H==3*Dim[l+1]);if(!#H,next);
   U=auxT(l);Y=spanT(H,U);
   L=vector(3,k,H*matker(Y-eigT[k]*matid(#Y)));
   for(k=1,3,
      A=rightT(testCh[k],l);
      for(j=1,3,
         req(#L[j]==Dim[l+1]);
         Q[k,j]+=dT[l+1]*trace(spanT(L[j],A)));));
 Q/=dT[2];
 req(Q==matrix(3,3,k,j,9*(k==j)-4));}
centerT();
print("Rank 26, omega block: ",lift(ohm)," ",eigT," ",[5,-4,-4]);
