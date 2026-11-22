gap> START_TEST("FFSqrt");
gap> for q in [2, 4, 8, 3, 5, 7, 9, 13, 17, 25, 41, 97, 257, 3^6, 1009, 61^2] do
>   F := GF(q);
>   for method in ["auto", "tonelli", "cipolla"] do
>       C := FFSqrtContext(F, method);
>       for a in F do
>           r := FFSqrt(C, a);
>           isSquare :=
>               a = Zero(F)
>               or Characteristic(F) = 2
>               or a ^ QuoInt(q - 1, 2) = One(F);
>           if isSquare then
>               Assert(0, r <> fail and r * r = a);
>           else
>               Assert(0, r = fail);
>           fi;
>       od;
>   od;
> od;
gap> 
gap> STOP_TEST("FFSqrt", 0);

