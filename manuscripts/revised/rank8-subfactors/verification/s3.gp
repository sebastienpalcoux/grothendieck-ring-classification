\\ Use the second even corner of silverpair.gp and the two trivalent columns.
Z0=D[7];
{coassoc(v0)=
  my(W,V,R,L,h);
  \\ ZZZ component on the root unit line.
  R=take(Z0,v0~,6,6,0,1);req(R[7]==Mat(v0));
  \\ ZZZ component on the root Z line.  The scalar c0 multiplies the cup.
  W=take(D[1],Mat(c0),6,6,6,1);
  V=vector(3,i,take(Z0,v0~,6,6,6,i));
  for(g=0,7,
    h=Z0[2][ix(6,g)];
    L=if(g==0,Mat(c0),if(g==6,v0*v0~,matrix(h,h)));
    R=W[g+1]+sum(i=1,3,if(V[i][g+1],v0[i]*V[i][g+1]));
    if(!R,req(!L),req(matsize(R)==[h,h]);req(!(L-R))));
  print("Coassociativity on both root lines");}
c0=5*r-7;s0=17-12*r;

{for(i=1,2,
   v7=if(i==1,[c0,s0,0]~,[c0,0,s0]~);
   coassoc(v7);
   T7=traces7(6,1,4,4,5,v7,c0);
   req(T7[1]==335167432*r-473998328 && T7[1]!=0 && T7[2]==T7[1]);
   print("S3: trace check on 8 and 11 dimensions, ratio 1"));}
