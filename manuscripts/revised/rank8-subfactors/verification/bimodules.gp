\\ Reuse the simple objects of the opposite root of q4.gp or silverpair.gp.
\\ No fusion data of the dual category are inputs. See the accompanying
\\ article for the root-coordinate convention and the trace test.
D=D1;
\\ The maps from V to Z0 Z0 with root vector J.  Calculate only the
\\ path giving vector x at (i,j), grouped by the intermediate vertex. Here h is the middle vertex of the root vector.
\\ On the cup line h is still the label of Z0.
{take(V,J,h,i,j,x)=
  my(v=V[4],t,W,N,M,b,c,r,s,L,a,o,p,q0);
  t=v[#v];
  for(k=1,#v,if(v[k][1]==ix(i,j)&&v[k][2]==x,t=v[k];break));
  req(t[1]==ix(i,j)&&t[2]==x);
  L=List();
  while(t[3],listput(L,t[3..4]);
    q0=src(anchor,t[3],t[4]);for(w=1,#v,if(v[w][1]==q0&&v[w][2]==t[5],t=v[w];break)));
  W=vector(#D,n,if(n==h+1,J,0));
  for(k=1,#L,
    a=L[#L+1-k];p=a[1];o=a[2];
    N=vector(#D);
    for(g=1,#RE[2],
      b=RE[2][g][1]+1;c=RE[2][g][2]+1;
      if(W[b]&&Z0[3][p,g]&&Z0[3][g,o],
        N[c]+=Z0[3][p,g]*W[b]*Z0[3][g,o]~));
    W=N);
  W;}

\\ Left action by a single coordinate functional on Z X_h Z.
\\ D is the list for the second root.  All labels start at zero.
rev7(e)=if(e%2,e+1,e-1);
kp7(A,B)=matconcat(apply(t->t*B,A));
dim7(U,i,j)=U[2][ix(i,j)];
{back7(H,a,b)=
  my(v=H[4],L=List(),t,p,Q);
  req(dim7(H,a,b)==1);
  for(k=1,#v,if(v[k][1]==ix(a,b),t=v[k];break));
  while(t[3],listput(L,[rev7(t[3]),rev7(t[4])]);
    p=src(anchor,t[3],t[4]);
    for(k=1,#v,if(v[k][1]==p&&v[k][2]==t[5],t=v[k];break)));
  req(t[1]==v[1][1]);
  Q=Mat(1);
  forstep(k=#L,1,-1,Q=Q*H[3][L[k][1],L[k][2]]);
  req(matsize(Q)==[1,1]&&Q[1,1]!=0);
  [L,Q[1,1]];}
\\ Pull the root projection back along the reversed path.  The block
\\ at (a,b) is indexed by both intermediate vertices in L X R.
{pull7(P,L,X,R,W)=
  my(B=P[1],E=RE[2],n=#D,N,e,f,i,j,k,l);
  forstep(u=#B,1,-1,
    e=B[u][1];f=B[u][2];N=matrix(n,n);
    for(g=1,#E,
      if(!L[3][e,g],next);
      i=E[g][1]+1;j=E[g][2]+1;
      for(q=1,#E,
        if(!R[3][q,f]||!X[3][g,q],next);
        k=E[q][1]+1;l=E[q][2]+1;
        if(!W[j,l],next);
        N[i,k]+=W[j,l]*kp7(L[3][e,g],kp7(X[3][g,q],R[3][q,f]))));
    W=N);
  W/P[2];}
\\ Order the coordinates of Hom(A X A,H) by the two summands
\\ 1,Z, then middle vertex t, X coordinate, right coordinate.
{basis7(X,h,a)=
 my(S=[0,a],P=List(),b,t,m,n);
 for(i=1,2,for(j=1,2,for(t=0,#D-1,
   b=S[i];m=dim7(X,b,t);n=dim7(D[S[j]+1],t,h);
   if(m*n,listput(P,[i,j,b,t,m,n])))));
 Vec(P);}
{action7(a,h,l,j,v,c)=
  my(P=back7(D[h+1],a,l),X=D[j+1],S=[D[1],D[a+1]],T=basis7(X,h,a),
     d=sum(k=1,#T,T[k][5]*T[k][6]),F=matrix(d,d),n=#D,R,L,W,O,
     q,b,t,m,u,U,Y,w=0,first,last);
  req(dim7(Z0,l,h)==1);
  for(i=1,2,for(rj=1,2,
    L=S[i];R=S[rj];W=matrix(n,n);w=0;
    for(k=1,#T,
      q=T[k];m=q[5]*q[6];
      if(q[1]==i&&q[2]==rj,W[1+q[3],1+q[4]]=matid(d)[,w+1..w+m]);
      w+=m);
    O=pull7(P,L,X,R,W);w=0;
    \\ Split both exterior A's by the coproduct. F acts on a row
    \\ covector from the right; the outer functional uses Z H Z.
    for(k=1,#T,
      q=T[k];b=q[3];t=q[4];m=q[5];u=q[6];
      first=w+1;last=w+m*u;w=last;
      if(!O[1+b,1+t],next);
      U=if(i==1,if(b==a,Mat(1)),if(b==0,Mat(c),Mat(v)));
      if(!U,next);
      Y=if(rj==1,if(q[2]==2&&t==l,Mat(1)),
        matconcat(vector(u,x,take(S[q[2]],if(q[2]==1,Mat(c),v~),a,t,h,x)[l+1])));
      if(!Y,next);
      req(matsize(Y)==[dim7(R,t,l),u]);
      Y=O[1+b,1+t]*kp7(U,kp7(matid(m),Y));for(col=first,last,F[,col]+=Y[,col-first+1]))));
  F;}

\\ Traces of the square of one commutator on E_h and on Hom(Fh,Fj).
{traces7(a,h,j,b,d,v,c)=
  my(t=[h,j],F,G);
  req(Z0==D[a+1] && h!=j && b!=d);
  vector(2,k,
    F=action7(a,h,b,t[k],v,c); G=action7(a,h,d,t[k],v,c);
    req(matsize(F)==matsize(G));
    req(#F==if(a==8,if(k==1,7,14),if(k==1,8,11)));
    trace((F*G-G*F)^2));}
