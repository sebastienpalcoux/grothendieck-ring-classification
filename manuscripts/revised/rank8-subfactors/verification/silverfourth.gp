\\ Exact connection and closure. Credits and license in README.md.
\\ S4. Vertices are 1 through 8, edges lexicographic, two loops last.
req(v)=if(!v,error("check failed"));
P0='Z^8-32*'Z^6+344*'Z^4-512*'Z^2+1936;
z=Mod('Z,P0);
ii=7*z^7/8448-101*z^5/4224+481*z^3/2112+157*z/1056;
y=ii-z;r=(-y^3+13*y)/10;h=(-y^3+23*y)/10;
req(polisirreducible(P0)&&ii^2==-1&&r^2==2&&h^2==7);
bar(b)=subst(lift(b),'Z,z-2*ii);
req(bar(ii)==-ii&&bar(r)==r&&bar(h)==h);
d=[1,3+r,5+3*r,5+3*r,5+4*r,5+4*r,7+5*r,11+8*r];
NN=[[2],[1,3,4],[2,7,8],[2,7,8],[6,7,8],[5,7,8],[3,4,5,6,8],[3,4,5,6,7,8,8]];
E=concat(vector(8,a,vector(#NN[a],j,[a,NN[a][j]])));
ne=#E;req(ne==28);
s(e)=E[e][1];
t(e)=E[e][2];
opp(e)=if(e>26,55-e,setsearch(Set(E),[t(e),s(e)]));
signedge(e)=if(e<opp(e),1,-1);
A=matrix(8,8,a,b,sum(e=1,ne,s(e)==a&&t(e)==b));
req(A*d~==d[2]*d~);
out=vector(8,a,select(e->s(e)==a,[1..ne]));
two(a,c)=concat(vector(#out[a],j,my(e=out[a][j],u=select(f->t(f)==c,out[t(e)]));vector(#u,k,[e,u[k]])));
T=matrix(8,8,a,c,two(a,c));
Q=matrix(8,8,a,c,if(#T[a,c],matrix(#T[a,c],#T[a,c])));
\\ On every L line we record a squared norm.  Opposite directions
\\ in opposite sectors have product d_a d_b.
rho=(2*r-1)/8;
{multip(e,p)=
  my(a=s(e),b=t(e),v=10*a+b,f=1);
  if(e>opp(e),return(1/multip(opp(e),1-p)));
  if(v==47,f=(10*r-2)/49);
  if(v==48,f=(40-4*r)/49);
  if(v==58,f=(7+35*r+25*h-22*r*h)/24);
  if(v==68,f=(7+35*r-25*h+22*r*h)/24);
  if(v==56,f=(35+28*r-h-5*r*h)/96/if(p,rho,1));
  if(v==78,f=(28-7*r)/8/if(p,1,rho));
  if(v==88,f=1/if(p,1,rho));
  f;}
H=vector(2,p,vector(ne,e,d[t(e)]*multip(e,p-1)));
{for(p=1,2,for(e=1,ne,req(H[p][e]*H[3-p][opp(e)]==d[s(e)]*d[t(e)])));}
\\ [u,v,e,f, a,b,c,d,m, A,B,C,D,n] denotes entry (uv,ef)
\\ with real and imaginary parts in the basis (1,r,h,rh).
{Seeds=[
[1,3,1,3,1,0,0,0,1,0,0,0,0,1],
[1,4,1,4,-1,0,0,0,1,0,0,0,0,1],
[3,5,4,8,0,0,0,0,1,-3,1,0,0,7],
[3,6,3,6,1,-5,0,0,7,0,0,0,0,1],
[3,6,4,9,-2,10,0,0,49,0,0,0,0,1],
[4,9,3,6,1,0,0,0,1,0,0,0,0,1],
[4,9,4,9,-1,5,0,0,7,0,0,0,0,1],
[3,7,3,7,1,2,0,0,7,0,0,0,0,1],
[3,7,4,10,40,-4,0,0,49,0,0,0,0,1],
[4,10,3,7,1,0,0,0,1,0,0,0,0,1],
[4,10,4,10,-1,-2,0,0,7,0,0,0,0,1],
[6,17,7,22,0,0,0,0,1,-1,1,0,0,1],
[6,18,6,18,7,-1,0,0,7,0,0,0,0,1],
[6,18,7,23,2,-3,0,0,7,0,0,0,0,1],
[7,23,6,18,-4,0,0,0,7,0,0,0,0,1],
[7,23,7,23,-5,4,0,0,7,0,0,0,0,1],
[6,19,6,19,21,-7,-10,1,49,0,0,0,0,1],
[6,19,7,24,164,62,64,-26,343,0,0,0,0,1],
[7,24,6,19,1,0,0,0,1,0,0,0,0,1],
[7,24,7,24,-21,7,10,-1,49,0,0,0,0,1],
[6,20,6,20,21,-7,10,-1,49,0,0,0,0,1],
[6,20,7,25,164,62,-64,26,343,0,0,0,0,1],
[7,25,6,20,1,0,0,0,1,0,0,0,0,1],
[7,25,7,25,-21,7,-10,1,49,0,0,0,0,1],
[6,21,6,21,-1,-2,0,0,7,0,0,0,0,1],
[6,21,7,27,40,-4,0,0,49,0,0,0,0,1],
[7,27,6,21,1,0,0,0,1,0,0,0,0,1],
[7,27,7,27,1,2,0,0,7,0,0,0,0,1],
[7,28,7,28,-1,0,0,0,1,0,0,0,0,1],
[7,26,7,26,1,0,0,0,1,0,0,0,0,1],
[9,18,10,23,0,0,0,0,1,1,-1,0,0,1],
[9,19,9,19,-21,7,-10,1,49,0,0,0,0,1],
[9,19,10,24,164,62,0,0,343,0,0,20,-2,49],
[10,24,9,19,5,3,-1,0,24,9,-4,-3,-1,24],
[10,24,10,24,21,-7,10,-1,49,0,0,0,0,1],
[9,20,9,20,-21,7,10,-1,49,0,0,0,0,1],
[9,20,10,25,164,62,0,0,343,0,0,-20,2,49],
[10,25,9,20,5,3,1,0,24,9,-4,3,1,24],
[10,25,10,25,21,-7,-10,1,49,0,0,0,0,1],
[9,21,9,21,1,2,0,0,7,0,0,0,0,1],
[9,21,10,27,-40,4,0,0,49,0,0,0,0,1],
[9,21,10,28,6,-2,0,0,7,0,0,0,0,1],
[10,27,9,21,0,-1,0,0,4,0,0,0,0,1],
[10,27,10,27,6,-2,0,0,7,0,0,0,0,1],
[10,27,10,28,0,1,0,0,4,0,0,0,0,1],
[10,28,9,21,1,0,0,0,1,0,0,0,0,1],
[10,28,10,27,8,2,0,0,7,0,0,0,0,1],
[10,26,10,26,-1,0,0,0,1,0,0,0,0,1],
[11,14,12,19,0,0,0,0,1,0,0,-9,-4,49],
[11,14,13,24,0,0,0,0,1,0,0,9,4,49],
[12,19,13,24,0,0,0,0,1,0,0,-3,1,7],
[11,15,11,15,0,0,-3,1,7,0,0,0,0,1],
[11,15,13,26,-4,6,0,0,7,0,0,0,0,1],
[13,26,11,15,1,0,0,0,1,0,0,0,0,1],
[13,26,13,26,0,0,3,-1,7,0,0,0,0,1],
[11,16,11,16,0,0,1,0,7,0,0,0,0,1],
[11,16,12,21,0,0,76,12,343,0,0,-36,-16,343],
[11,16,13,27,12,-11,-10,1,49,-30,3,12,-11,49],
[11,16,13,28,-21,7,-11,6,98,1,2,-3,1,14],
[12,21,11,16,0,0,-1,2,12,0,0,1,5,84],
[12,21,12,21,0,0,3,-1,49,0,0,0,0,1],
[12,21,13,27,30,-31,-12,11,84,-8,3,-2,3,12],
[12,21,13,28,-11,11,7,-4,24,1,-2,1,1,24],
[13,27,11,16,7,-14,-10,-1,168,56,-14,1,5,168],
[13,27,12,21,-10,1,3,-1,98,3,-1,0,-1,14],
[13,27,13,27,0,0,-10,1,49,0,0,0,0,1],
[13,27,13,28,0,0,3,-1,28,-1,0,0,0,4],
[13,28,11,16,-28,7,-8,2,84,14,-28,10,1,84],
[13,28,12,21,6,19,8,2,49,0,0,-6,-5,49],
[13,28,13,27,0,0,-2,10,49,2,4,0,0,7],
[12,20,12,20,0,0,3,-15,49,0,0,0,0,1],
[12,20,13,25,-84,77,-6,-19,588,-2,3,4,-3,12],
[13,25,12,20,14,-21,-8,-9,588,0,-7,6,-5,84],
[13,25,13,25,0,0,-3,15,49,0,0,0,0,1],
[15,20,16,25,0,0,0,0,1,0,0,3,-1,7],
[16,26,16,26,0,0,-3,1,7,0,0,0,0,1],
[15,21,15,21,0,0,-3,1,49,0,0,0,0,1],
[15,21,16,27,30,-31,12,-11,84,-8,3,2,-3,12],
[15,21,16,28,-11,11,-7,4,24,1,-2,-1,-1,24],
[16,27,15,21,-10,1,-3,1,98,3,-1,0,1,14],
[16,27,16,27,0,0,10,-1,49,0,0,0,0,1],
[16,27,16,28,0,0,-3,1,28,-1,0,0,0,4],
[16,28,15,21,6,19,-8,-2,49,0,0,6,5,49],
[16,28,16,27,0,0,2,-10,49,2,4,0,0,7],
[21,27,21,28,0,0,0,0,1,2,-1,0,0,4],
[21,28,21,27,0,0,0,0,1,4,-6,0,0,7],
[27,27,27,27,1,-1,0,0,1,0,0,0,0,1],
[27,27,27,28,0,0,0,0,1,2,-1,0,0,4],
[27,28,27,27,0,0,0,0,1,4,-6,0,0,7]];}
num(a)= (a[1]+a[2]*r+a[3]*h+a[4]*r*h)/a[5];
{seed(b)=
 my(u=b[1],v=b[2],e=b[3],f=b[4],val=num(b[5..9])+ii*num(b[10..14]),k,i,j,a,c);
 for(tau=1,4,
   a=s(e);c=t(f);k=T[a,c];i=setsearch(k,[u,v]);j=setsearch(k,[e,f]);
   req(i&&j&&(!Q[a,c][i,j]||Q[a,c][i,j]==val));
   Q[a,c][i,j]=val;
   val*= -ii*signedge(e)*signedge(opp(v))*d[c]/d[t(e)];
   [u,v,e,f]=[opp(e),u,f,opp(v)]);}
for(k=1,#Seeds,seed(Seeds[k]));
{qtest()=
 my(L,J,v,B,W);
 for(a=1,8,for(b=1,8,
   L=T[a,b];if(!#L,next);B=Q[a,b];
   v=vectorv(#L,j,if(L[j][2]==opp(L[j][1]),signedge(L[j][1])/d[a]));
   for(p=1,2,
    W=matdiagonal(vector(#L,i,H[p][L[i][1]]*H[3-p][L[i][2]]));
    if(W*B!=bar(B~)*W,error("adjoint ",[a,b,p]));
    req(!(B*v)&&B^2==matid(#L)-v*v~*W/d[2]);
   )));
}
qtest();print("Q ok");
print(matrix(8,8,i,j,if(Q[i,j],lift(trace(Q[i,j])))));

aux=1000273;zz=Mod(284781,aux);
req(isprime(aux)&&subst(P0,'Z,zz)==0);
red(x)=subst(lift(x),'Z,zz)*Mod(1,aux);
three(a,c)=concat(vector(#out[a],j,my(e=out[a][j],u=T[t(e),c]);vector(#u,k,concat([e],u[k]))));
P=matrix(8,8,a,c,three(a,c));
{first(M,D)=
 matrix(#D,#D,i,j,my(x=D[i],y=D[j],a=s(x[1]),b=t(x[2]));if(x[3]==y[3],
  M[a,b][setsearch(T[a,b],x[1..2]),setsearch(T[a,b],y[1..2])]));}
{second(M,D)=
 matrix(#D,#D,i,j,my(x=D[i],y=D[j],a=t(x[1]),b=t(x[3]));if(x[1]==y[1],
  M[a,b][setsearch(T[a,b],x[2..3]),setsearch(T[a,b],y[2..3])]));}
K=vector(2,p,matrix(8,8,a,c,if(#T[a,c],matrix(#T[a,c],#T[a,c]))));
for(c=1,8,if(#T[1,c],K[1][1,c]=Mat(1)));
\\ At step n, fill the columns with middle vertex a, terminal b.
\\ M contains all equations from the preceding row of starts.
{step(n)=
 my(p=1+n%2,U=select(x->(A^(n-1))[1,x],[1..8]),V=select(x->(A^n)[1,x],[1..8]),
    V0=if(n>1,select(x->(A^(n-2))[1,x],[1..8]),[]),
    J=matrix(8,8),G=matrix(8,8),D,M,N,B,C,W,F,L,Y,O,X,Z1,Z2,H0,q,k,g,m,o,e,u,r0,v0,R0);
 for(l=1,#U,for(b=1,8,
   k=U[l];D=P[k,b];if(!#D,next);
   J[k,b]=first(K[3-p],D);G[k,b]=second(Q,D)*J[k,b];
 ));
 for(a=1,8,for(b=1,8,
   if(!A[a,b],next);
   F=select(e->s(e)==a&&t(e)==b,[1..ne]);
   L=select(e->t(e)==a&&setsearch(V,s(e)),[1..ne]);if(!#L,next);
   W=concat(vector(#L,j,my(e=L[j]);vector(#T[s(e),b],l,[e,l])));
   if(!#W,next);
   O=select(x->setsearch(V0,s(W[x][1])),[1..#W]);
   N=setminus([1..#W],O);if(!#N,next);
   M=List();
   for(l=1,#U,
     k=U[l];D=P[k,b];C=T[k,a];if(!#C,next);
     for(i=1,#C,
       B=matrix(#D,#W);
       for(j=1,#C,if(i==j||Q[k,a][j,i],
         e=C[j][2];m=s(e);
         for(y0=1,#T[m,b],
           o=setsearch(D,concat([C[j][1]],T[m,b][y0]));g=setsearch(W,[e,y0]);req(o&&g);
           if(i==j,B[,g]+=G[k,b][,o]);
           if(Q[k,a][j,i],B[,g]-=Q[k,a][j,i]*J[k,b][,o]);
         );
       ));listput(M,B~);
     );
   );
   M=matconcat(Vec(M))~;
   R0=matindexrank(red(vecextract(M,[1..matsize(M)[1]],N)));
   r0=R0[1];v0=vecextract(N,R0[2]);
   if(#O,
     Y=matrix(#O,#F,i,j,my(w=W[O[i]],e=w[1],m=s(e));K[p][m,b][w[2],setsearch(T[m,b],[e,F[j]])]);
   ,
     O=setminus(N,vecsort(v0));Y=matid(#F);
   );
   if(#r0+#O!=#W,error("rank ",[n,a,b,#W,#r0,#O]));
   req(#O==#Y[,1]);
   Z1=vecextract(M,r0,v0);Z2=vecextract(M,r0,O);
   X=matrix(#W,#F);
   H0=if(#r0,-matsolve(Z1,Z2*Y),[]);
   for(i=1,#O,X[O[i],]=Y[i,]);
   for(i=1,#r0,X[v0[i],]=H0[i,]);
   if(n==1&&a==1,X*=signedge(T[2,2][1][1])/(d[2]*X[1,1]));
   if(M*X,error("slide ",[n,a,b]));
   for(i=1,#W,
     e=W[i][1];m=s(e);
     for(j=1,#F,K[p][m,b][W[i][2],setsearch(T[m,b],[e,F[j]])]=X[i,j]));
 ));
}
for(n=1,7,step(n));

\\ Recover R metrics through successive rows. Positivity follows
\\ recursively by pullback from the positive one-dimensional root.
W=vector(2,j,matrix(ne,ne));W[1][1,1]=1;
{metric()=
 my(p,U,a,D,Z1,Z2,B,u,v,e,f);
 for(n=0,7,
  p=1+n%2;U=select(x->(A^n)[1,x],[1..8]);
  for(l=1,#U,for(b=1,8,
   a=U[l];D=T[a,b];if(!#D,next);B=K[p][a,b];
   req(matrank(red(B))==#D);
   Z1=matrix(#D,#D,i,j,if(D[i][2]==D[j][2],H[p][D[i][2]]*W[p][D[i][1],D[j][1]]));
   req(matrank(red(Z1))==#D);
   Z2=bar(B~)*Z1*B;
   for(i=1,#D,for(j=1,#D,
     u=D[i];v=D[j];e=u[2];f=v[2];
     if(u[1]==v[1],W[3-p][e,f]=Z2[i,j]/H[p][u[1]]);
   ));
  ));
 );
 for(p=1,2,for(a=1,8,for(b=1,8,
  D=T[a,b];if(!#D,next);B=K[p][a,b];
  Z1=matrix(#D,#D,i,j,if(D[i][2]==D[j][2],H[p][D[i][2]]*W[p][D[i][1],D[j][1]]));
  Z2=matrix(#D,#D,i,j,if(D[i][1]==D[j][1],H[p][D[i][1]]*W[3-p][D[i][2],D[j][2]]));
  if(bar(B~)*Z1*B!=Z2,error("metric ",[p,a,b]));
 )));}
{slides()=
 my(x,Y,B,u,v,D);
 for(p=1,2,for(a=1,8,for(b=1,8,
   D=P[a,b];if(!#D,next);
   B=first(K[p],D)*second(K[3-p],D);
   if(B*first(Q,D)!=second(Q,D)*B,error("final slide ",[p,a,b]));
   for(i=1,#out[a],
     x=out[a][i];if(t(x)!=b,next);
     u=vectorv(#D,k,my(w=D[k]);if(w[2]==opp(w[1])&&w[3]==x,signedge(w[1])/d[a]));
     v=vectorv(#D,k,my(w=D[k]);if(w[3]==opp(w[2])&&w[1]==x,signedge(w[2])/d[b]));
     if(B*u!=v,error("cup ",[p,a,b]));
   );
 )));}
slides();metric();print("unitary and dual");
\\ A fiber with endpoints a,b has index 8(a-1)+b.
ix(a,b)=8*(a-1)+b;
src(p,e,f)=ix(s(e),s(f));
dst(p,e,f)=ix(t(e),t(f));
nedge=ne;RE=[E,E];
{idmod()=
 my(V=vector(64),Y=matrix(ne,ne));
 for(i=1,8,V[ix(i,i)]=1);
 for(e=1,ne,Y[e,e]=Mat(1));
 [0,V,Y,List()];}
{times(F)=
 my(p=F[1],V=F[2],Y=F[3],W0=vector(64),B=matrix(ne,ne),O=matrix(8,ne),
     u,v,q,k,g,f,M,x,y0,c0,c1,L,Z0);
 for(a=1,8,for(e=1,ne,
   x=ix(a,t(e));O[a,e]=W0[x];W0[x]+=V[ix(a,s(e))]));
 for(a=1,8,for(b=1,8,
   L=T[a,b];if(!#L,next);
   for(i=1,#L,for(j=1,#L,
     k=K[1+p][a,b][i,j];if(!k,next);
     [g,v]=L[i];[u,f]=L[j];
     for(e=1,ne,
       M=Y[e,g];if(!M,next);
       x=src(1-p,e,f);y0=dst(1-p,e,f);
       if(!B[e,f],B[e,f]=matrix(W0[y0],W0[x]));
       c0=O[s(e),u];c1=O[t(e),v];Z0=M*k;
       for(j0=1,#Z0,for(i0=1,#Z0[,j0],B[e,f][c1+i0,c0+j0]+=Z0[i0,j0]));
     );
   ));
 ));
 [1-p,W0,B];}
\\ The fifth entry of each record is a column number at the previous
\\ vertex.  The vector itself is dropped before replay in characteristic zero.
{basis(G,j,h0)=
   my(p=G[1],W=G[2],A=red(G[3]),out=vector(64,k,List()),T=List(),
      U=vector(64,k,List()),P=vector(64,k,List()),i=1,x,h,v,t,f,e,b,u,l,q,y,c);
   for(a=1,nedge,for(g=1,#RE[1+p],if(A[a,g],
      listput(out[src(p,a,g)],[a,g,dst(p,a,g)]))));
   req(W[j+1]>=h0);
   listput(T,[j+1,1,0,0,0,vectorv(W[j+1],j0,Mod(j0==h0,aux))]);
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
   [vector(64,a,#P[a]),vector(#T,k,T[k][1..5])];}
\\ Evaluate the recorded paths, with no row operations on these vectors.
{embed(G,V,T,h0)=
   my(U=vector(64,k,if(V[k],matrix(G[2][k],V[k]))),A=G[3],s=G[1],x,y,r,e,f,w);
   U[T[1][1]]=Mat(vectorv(G[2][T[1][1]],i,i==h0));
   for(i=2,#T,
     r=T[i];y=r[1];e=r[3];f=r[4];x=src(s,e,f);
     w=A[e,f]*U[x][,r[5]];U[y][,r[2]]=w);
   U;}
\\ For every root coordinate build a cyclic subrepresentation.
\\ An old coordinate must give the identical matrices in the same path basis.
{decompose(G,D)=
   my(p=G[1],W=G[2],B=G[3],E=vector(64,k,List()),J=List(),F,T,U,V,L,R,b,x,y,Q,
      Y);
   for(j=0,7,for(h0=1,W[j+1],
      req(W[j+1]>=h0);listput(J,j);
      F=D[8*p+j+1];if(F,req(F[1]==p));
      if(!F,T=basis(G,j,h0);V=T[1];T=T[2];F=[p,V,matrix(nedge,#RE[p+1]),T],
              V=F[2];T=F[4]);
      req(V[1..8]==vector(8,k,k==j+1));
      U=embed(G,V,T,h0);
      for(k=1,64,if(V[k],listput(E[k],U[k])));
      \\ Compute the restrictions for a new summand using a left inverse.
      if(!D[8*p+j+1],
        L=vector(64);for(k=1,64,if(V[k],
          R=matindexrank(red(U[k]))[1];req(#R==V[k]);
          L[k]=[R,vecextract(U[k],R,[1..V[k]])^-1])));
      for(e=1,nedge,for(f=1,#RE[p+1],
        x=src(p,e,f);y=dst(p,e,f);if(!V[x],next);
        b=B[e,f];
        if(!b,req(!F[3][e,f]);next);
        Y=b*U[x];
        if(!Y,req(!F[3][e,f]);next);
        req(V[y]);
        if(!D[8*p+j+1],
           F[3][e,f]=L[y][2]*vecextract(Y,L[y][1],[1..V[x]]));
        if(U[y]*F[3][e,f]!=Y,error("intertwiner ",[j,e,f]));
      ));
      D[8*p+j+1]=F));
   \\ Check spanning and independence. Nonzero determinant after
   \\ specialization proves nonzero determinant over the number field.
   for(k=1,64,if(W[k],Q=matconcat(Vec(E[k]));req(#Q==W[k]&&matrank(red(Q))==W[k]),req(!#E[k])));
   [D,Vec(J)];}
\\ Confirm generation by path vectors in the final bases, including the unit.
{cycliccheck(F)=
   my(p=F[1],V=F[2],T=F[4],N=vector(64),x,y,r,e,f);
   req(T[1][1]<=8 && T[1][2]==1);
   N[T[1][1]]=1;
   for(i=2,#T,
     r=T[i];y=r[1];e=r[3];f=r[4];x=src(p,e,f);
     req(dst(p,e,f)==y&&r[5]>=1&&r[5]<=N[x]);
     N[y]++;req(N[y]==r[2]);
     req(F[3][e,f][,r[5]]==vectorv(V[y],s,s==r[2])));
   req(N==V);}
{test()=
  my(D=vector(16),G,J,sequence=[0,9,2,3,14,15,4,5,6,7,10,11,12,13,1,8],k,f);
  D[1]=idmod();
  D[1][4]=basis(D[1],0,1)[2];
  for(v=1,16,
    k=sequence[v];G=times(D[k+1]);
    J=decompose(G,D);D=J[1];
    req(J[2]==NN[1+k%8]-vector(#NN[1+k%8],j,1));
  );
  for(i=1,16,cycliccheck(D[i]));
  for(i=1,8,req(D[i][2]==D[i+8][2]));
  print(vector(16,i,vecsum(D[i][2])));
  print(vector(8,i,vector(8,j,D[j][2][ix(i,1)..ix(i,8)])));
  D;}
D0=test();
\\ Additional reverse-root closure. Both sectors use the same A.
K=[K[2],K[1]];
D1=test();
LM=[A,A];

\\ Additional output. Multiplication by the generating arrow on the right.
print(vector(8,i,vector(8,j,LM[1][i,0+j])));
print(vector(8,i,vector(8,j,LM[2][i,0+j])));
\\ Odd duality from the multiplicities of the unit in both products.
print(vector(8,i,vector(8,j,D1[8+j][2][ix(i,1)])));
print(vector(8,i,vector(8,j,D0[8+j][2][ix(i,1)])));
print("silverfourth complete");
