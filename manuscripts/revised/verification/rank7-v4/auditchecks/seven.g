# Optional group audit. All small groups at the integral candidate orders.
# Tested with GAP 4.15.1 and SmallGrp. Output is read by groups.py.
SetPrintFormattingStatus("*stdout*",false);
irrseven:=[];;
for n in [7,16,22,24,39,42,48,52,55,60,120,360] do
  for G in AllSmallGroups(Size,n,NrConjugacyClasses,7) do
    irrseven:=Irr(G);;
    if Length(irrseven)<>7 then Error("wrong rank"); fi;
    tensorseven:=List(irrseven,a->List(irrseven,b->List(irrseven,c->ScalarProduct(a*b,c))));;
    Print(IdGroup(G),"|",StructureDescription(G),"|",tensorseven,"\n");
  od;
od;
QUIT;
