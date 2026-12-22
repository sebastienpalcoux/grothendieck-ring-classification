\\ The common rank-thirty-six problem.
z=Mod(x,polcyclo(120)); r=z^15+z^-15; h=1+2*(z^24+z^-24); ii=z^30;
t=[0,0,0,0,90,90,90,90,48,48,72,72,18,18,42,42,60,60,60,60,105,105,108,108,12,12,33,57,40,80,100,20,25,25,65,65];
T=matdiagonal(apply(k->z^(k+5),t));
J=[5,7,13,15,17,19,23,25,33,35];
E=matid(36); d=matrix(36,10,i,j,((i==J[j])-(i==J[j]+1))/r);
b=vector(36,i,i-sum(j=1,10,J[j]<i));
\\ The real part of S on the 26 sums and single labels.
\\ Nonzero entries are signed codes for rows of coeff, in the basis
\\ (1,r,h,rh), divided by 120. Negative codes negate all four entries.
codes=[1,17,22,19,9,20,21,5,21,5,12,12,8,2,16,3,10,10,18,18,13,13,13,13,13,13;17,1,19,22,9,20,5,21,5,21,12,12,-8,-2,-16,-3,-10,-10,-18,-18,-13,-13,-13,-13,-13,-13;22,19,1,17,20,9,-21,-5,-21,-5,-12,-12,-2,-8,-3,-16,-10,-10,-18,-18,13,13,13,13,13,13;19,22,17,1,20,9,-5,-21,-5,-21,-12,-12,2,8,3,16,10,10,18,18,-13,-13,-13,-13,-13,-13;9,9,20,20,-9,-20,12,12,12,12,-12,-12,0,0,0,0,0,0,0,0,0,0,0,0,0,0;20,20,9,9,-20,-9,-12,-12,-12,-12,12,12,0,0,0,0,0,0,0,0,0,0,0,0,0,0;21,5,-21,-5,12,-12,-14,-4,25,7,-9,20,-10,-10,-18,-18,-6,15,-11,24,0,0,0,0,0,0;5,21,-5,-21,12,-12,-4,-14,7,25,-9,20,10,10,18,18,6,-15,11,-24,0,0,0,0,0,0;21,5,-21,-5,12,-12,25,7,-14,-4,20,-9,-10,-10,-18,-18,15,-6,24,-11,0,0,0,0,0,0;5,21,-5,-21,12,-12,7,25,-4,-14,20,-9,10,10,18,18,-15,6,-24,11,0,0,0,0,0,0;12,12,-12,-12,-12,12,-9,-9,20,20,9,-20,0,0,0,0,0,0,0,0,0,0,0,0,0,0;12,12,-12,-12,-12,12,20,20,-9,-9,-20,9,0,0,0,0,0,0,0,0,0,0,0,0,0,0;8,-8,-2,2,0,0,-10,10,-10,10,0,0,-8,-2,16,3,-10,-10,18,18,-13,-13,-13,-13,13,13;2,-2,-8,8,0,0,-10,10,-10,10,0,0,-2,-8,3,16,-10,-10,18,18,13,13,13,13,-13,-13;16,-16,-3,3,0,0,-18,18,-18,18,0,0,16,3,0,0,18,18,0,0,-23,-23,23,23,0,0;3,-3,-16,16,0,0,-18,18,-18,18,0,0,3,16,0,0,18,18,0,0,23,23,-23,-23,0,0;10,-10,-10,10,0,0,-6,6,15,-15,0,0,-10,-10,18,18,-6,15,11,-24,0,0,0,0,0,0;10,-10,-10,10,0,0,15,-15,-6,6,0,0,-10,-10,18,18,15,-6,-24,11,0,0,0,0,0,0;18,-18,-18,18,0,0,-11,11,24,-24,0,0,18,18,0,0,11,-24,0,0,0,0,0,0,0,0;18,-18,-18,18,0,0,24,-24,-11,11,0,0,18,18,0,0,-24,11,0,0,0,0,0,0,0,0;13,-13,13,-13,0,0,0,0,0,0,0,0,-13,13,-23,23,0,0,0,0,-13,23,-13,23,-13,23;13,-13,13,-13,0,0,0,0,0,0,0,0,-13,13,-23,23,0,0,0,0,23,-13,23,-13,23,-13;13,-13,13,-13,0,0,0,0,0,0,0,0,-13,13,23,-23,0,0,0,0,-13,23,-13,23,13,-23;13,-13,13,-13,0,0,0,0,0,0,0,0,-13,13,23,-23,0,0,0,0,23,-13,23,-13,-23,13;13,-13,13,-13,0,0,0,0,0,0,0,0,13,-13,0,0,0,0,0,0,-13,23,13,-23,0,0;13,-13,13,-13,0,0,0,0,0,0,0,0,13,-13,0,0,0,0,0,0,23,-13,-23,13,0,0];
coeff=[-5,15,-3,-3;-5,0,3,0;-10,0,6,0;-15,15,3,-3;0,0,-6,6;15,0,-3,0;-15,15,-3,3;5,0,3,0;0,15,0,-3;0,0,6,0;30,0,-6,0;0,0,0,6;20,0,0,0;15,15,-3,-3;15,0,3,0;10,0,6,0;5,15,3,-3;0,0,12,0;5,15,-3,3;0,15,0,3;0,0,6,6;-5,15,3,3;40,0,0,0;30,0,6,0;15,15,3,3];
V=coeff*[1,r,h,r*h]~/120;
P=matrix(36,36,i,j,if(codes[b[i],b[j]],sign(codes[b[i],b[j]])*V[abs(codes[b[i],b[j]])],0));
if(P!=P~||P^2!=E-d*d~||P*d!=0*d,error("sums"));
\\ All columns initially known by Galois transport from the unit.
A=E[,1..4];
a=(1+h)/2; am=1-a;
qv(f,w)=r/(2*(2+f)*(1+(f^6+3*w*f^3)^2));
qB(f)=r/(4*(2+f));
qC(w)=r/(2*h*(1+(w-1)^2));
qD=r/(4*h);
qE(f)=f^2/(12*h);
qG=1/(4*h);
q=[qv(a,r),qv(a,-r),qv(am,r),qv(am,-r),qB(a),qB(a),qB(am),qB(am),qC(r),qC(-r),qC(r),qC(-r),qD,qD,qD,qD,qE(a),qE(a),qE(am),qE(am),2*qE(a),2*qE(am),qG,qG,qG,qG,2*qG,2*qG,1/6,1/6,1/6,1/6,1/6,1/6,1/6,1/6]~;
if(P[,1]!=q,error("first column"));
gal(y,k)=subst(lift(y),x,z^k);
for(j=1,4,k=[1,11,7,13][j];if(P[,j]!=gal(r,k)/r*apply(t0->gal(t0,k),q),error("vacuum translates",j)));
W=concat(A,P*A);
for(k=1,119,if(gcd(k,120)==1,m=lift(-1/Mod(k,120));L=T^k*P*A;W=concat(W,L);if(P*L!=T^m*apply(t0->gal(t0,k),P*A)*z^(5*m),error("transport",k))));
W=matimage(W);
print("dim ",matsize(W)[2]);
extend(W)={my(c=matsize(W)[2],V=matker(concat(W,T*W))[1..c,],V2=matker(concat(T*P*W,W))[1..c,]);matimage(matconcat([W,T*P*W*V,T^119*W*V2]))};
W=extend(W);
print("dim ",matsize(W)[2]);
W=extend(W);
print("dim ",matsize(W)[2]);
\\ On the ten differences, recover the two integral constraints from P alone.
toint(y)={my(w=lift(y));if(poldegree(w)>0,error("nonconstant"));w=polcoef(w,0);if(type(w)!="t_INT",error("nonintegral"));w};
rat(i)=vector(10,j,P[i,J[j]]/q[J[j]]);
parities(i)={my(M=P*matdiagonal(vector(36,j,P[i,j]/q[j]))*P);matrix(10,10,u,v,toint(2*M[J[u],J[v]])%2)};
if(rat(2)!=[1,1,1,1,-1,-1,-1,-1,-1,-1]||parities(2)!=matconcat([0*matid(4),matid(4),matrix(4,2);matid(4),0*matid(4),matrix(4,2);matrix(2,4),matrix(2,4),matid(2)]),error("parity at U"));
if(rat(3)!=[a^2,am^2,-1,-1,-am^4,-a^4,-1,-1,1,1]||parities(3)[1..4,5..8]!=[0,1,1,1;1,1,0,0;1,0,1,1;1,0,1,1],error("second parity"));
if(rat(29)[9..10]!=[-1,2],error("ternary"));
\\ The unique extension.
m0=(5-h)/10; m1=1-m0; g=1/h;
j0=(g-1)/2; j1=(g+1)/2;
M=[m0,m1,-g,-g;m1,m0,g,g;-g,g,j0,j1;-g,g,j1,j0];
W8=-ii/r*matconcat([M,M;M,-M]);
S=P+d*matconcat([W8,matrix(8,2);matrix(2,8),ii*matid(2)])*d~;
C=E-2*d*d~;
if(S!=S~||S^2!=C||S*T*S!=T^119*S*T^119,error("modular"));
U=T^119;
check(y)={my(m=toint(y));if(m<0,error("negative"));m};
N=vector(36,i,apply(check,S*matdiagonal(vector(36,j,S[i,j]/q[j]))*S*C));
if(N[1]!=E,error("unit"));
if(vector(36,i,q~*T^2*N[i]*U^2*q)!=vector(36,i,C[i,i]),error("second indicators"));
row(M)=vector(36,i,Vec(M[i,]));
coords(y)={my(P0=lift(120*y),c=vector(32,i,polcoef(P0,i-1)));if(denominator(c)!=1,error("scale"));c};
print(t);
print(row(apply(coords,S)));
print(apply(row,N));
\\ Characters of the two based rings. A3 begins 1,f,X,fX. The Python wrapper reorders it for the JSON file.
neg(f,j,m0)={my(X=if(m0==2,[1,f,f*j,j],[1,f,j,f*j]));concat(X,-X)};
pos(f,w,m0)={my(y=f^6+3*w*f^3,X=if(m0==2,[1,(-f+2*(f-1)*y)/3,(-2*f+(2+f)*y)/3,(2*f+(1+2*f)*y)/3],[1,f,y,f*y]));concat(X,X)};
characters(m0,s0)=Mat([pos(a,r,m0),pos(a,-r,m0),pos(am,r,m0),pos(am,-r,m0),neg(a,ii,m0),neg(a,-ii,m0),neg(am,s0*ii,m0),neg(am,-s0*ii,m0)]~);
F0=matrix(36,8,i,j,S[i,j]/q[j]);
fun(m0,s0)=F0*(characters(m0,s0)~)^-1;
for(i=2,3,Fbad=fun(i,-1);if(Fbad[5,3]!=if(i==2,3-1/h,(5+1/h)/2),error("other orientation not excluded")));
Fs=vector(2,k,apply(check,fun(k+1,1)));
for(k=1,2,if(Fs[k][,1]!=sum(j=1,4,E[,j])||Fs[k][,5]!=sum(j=5,8,E[,j]),error("induction")));
print(apply(row,Fs));
print("rot36 ok");
quit
