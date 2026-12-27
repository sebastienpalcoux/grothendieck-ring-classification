\\ Run after silverfourth.gp. Array indices are one more than vertex labels.
\\ For F_1 the unit cup has root path 0,1,0. Transport it along the
\\ first auxiliary arrow on each side. The contribution at 1,0,1 uses
\\ just the unique reversed arrow. No metric is needed in this ratio.
{sign4(M)=
  my(F=M[2][3],c=F[1,2]*F[2,1]);
  req(E[1]==[1,2] && E[2]==[2,1] && opp(1)==2);
  req(F[1,2]==Mat(1) && F[2,1]==Mat((r-3)/7));
  req(c*d[2]==Mat(-1));}
sign4(D0);
sign4(D1);
print("S4: pivotal sign -1 at X1 in both shadings");
