insertblock(X,k,B)={for(i=1,matsize(B)[1],for(j=1,matsize(B)[2],X[k+i-1,k+j-1]=B[i,j]));X};
\\ All arithmetic in Q(zeta_156). The three choices mark the induction set.
z=Mod(x,polcyclo(156)); h=z^12; ii=z^39;
r=sum(j=0,12,h^(j*j)); if(r^2!=13,error("root"));
a=1/(2340+648*r); b=5/18-a;
E=matid(26); C=E;
forstep(j=17,19,2,C[,j]=E[,j+1];C[,j+1]=E[,j]);
t=concat([vector(10),vector(3,i,52),vector(3,i,104),[39,39,117,117],vector(6,i,(24*i^2)%156)]);
T=matdiagonal(vector(26,j,z^t[j])); U=T^155;
M=matrix(26,26);
M=insertblock(M,1,[a,b,1/4,1/36;b,a,1/4,1/36;1/4,1/4,3/4,-1/4;1/36,1/36,-1/4,11/36]);
for(j=5,26,v=if(j<=16,[1,1,0,2]/9,if(j<=20,[1,1,-1,-1]/4,[1,-1,0,0]/r));for(i=1,4,M[i,j]=v[i];M[j,i]=v[i]));
J(n)=matrix(n,n,j,k,1);
d=[1,-1]~;
M=insertblock(M,17,matconcat([-J(2)/4+ii*d*d~/2,J(2)/4;J(2)/4,-J(2)/4-ii*d*d~/2]));
M=insertblock(M,21,matrix(6,6,j,k,-(h^(4*j*k)+h^(-4*j*k))/r));
L0=3*matid(12);
L0=insertblock(L0,7,3*matid(6)+matconcat([-J(3),J(3);J(3),-J(3)]));
v(j)=matid(12)[,j]-matid(12)[,j+1];
{L(k)=
 if(k==0,return(L0));
 my(f=v(2*k+1),g=v(7),w=v(10));
 L0+(f+g+w)*(f+g+w)~-3*(f*f~+g*g~+w*w~)
}
{tab(k)=
 my(p=if(k==1,
 [1,7,11,11,11,12,17,18;0,2,3,3,3,3,5,5;1,-1,0,0,0,-1,0,1;1,3,2,2,2,-3,-2,-1;1,2,-1,-1,-1,0,0,1;1,0,2,-1,-1,0,1,-1;1,0,-1,2,-1,0,1,-1;1,0,-1,-1,2,0,1,-1],
 [1,3,3,3,4,18,19,21;0,1,1,1,1,5,5,6;1,0,0,0,-1,-1,0,1;1,2,2,2,-3,1,2,-3;1,1,1,1,2,-1,0,0;1,2,-1,-1,0,1,-1,0;1,-1,2,-1,0,1,-1,0;1,-1,-1,2,0,1,-1,0]));
 p=insertblock(p,1,[1,r;1,-r]*p[1..2,1..8]);p
}
check(y)={my(w=lift(y));if(poldegree(w)>0,error("nonconstant"));w=polcoef(w,0);if(type(w)!="t_INT"||w<0,error("multiplicity"));w};
coords(y)={my(w=lift(468*y),f=vector(48,j,polcoef(w,j-1)));if(denominator(f)!=1,error("scale"));f};
row(M)=vector(26,i,Vec(M[i,]));
print(t);
{for(k=0,2,
 S=M; S=insertblock(S,5,(3*L(k)-J(12))/9);
 if(S!=S~||S^2!=C||S*T*S!=U*S*U,error("modular"));
 q=S[,1]; N=vector(26,i,apply(check,S*matdiagonal(vector(26,j,S[i,j]/q[j]))*S*C));
 if(N[1]!=E||vector(26,i,q~*T^2*N[i]*U^2*q)!=vector(26,i,C[i,i]),error("fusion"));
 F=vector(2,i,apply(check,S[1..26,1..8]*tab(i)));
 for(i=1,2,if(F[i][,1]!=sum(j=1,8,E[,j]),error("induction")));
 print(row(apply(coords,S)));
 print(apply(row,N));
 print(apply(row,F))
)}
print("q26 ok");
quit
