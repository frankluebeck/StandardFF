#############################################################################
##
#A  SimpleRandom.gd                                              Frank Lübeck
##  
##  The files Util.g{i,d}  contain code for some utiltiy functions.
##  

DeclareGlobalFunction("StandardAffineShift");

DeclareGlobalFunction("FindLinearCombination");

DeclareGlobalFunction("OrderModBound");

DeclareOperation("InvModCoeffs", [IsList, IsList]);

if not IsBound(DLog) then
  DeclareGlobalName("DLogShanks");
  DeclareGlobalName("DLog");
fi;

DeclareGlobalFunction("FindConjugateZeroes");
DeclareGlobalFunction("FindConjugateZeroesChar2");
DeclareGlobalFunction("ZeroesConway");

DeclareGlobalFunction("BerlekampMassey");
DeclareGlobalFunction("MinimalPolynomialByBerlekampMassey");
DeclareGlobalFunction("MinimalPolynomialByBerlekampMasseyShoup");

DeclareGlobalFunction("FetchMoreFactors");

DeclareGlobalFunction("StandardValuesBrauerCharacter");
DeclareGlobalFunction("IsGaloisInvariant");
DeclareGlobalFunction("SmallestDegreeFrobeniusCharacterValue");
DeclareGlobalFunction("StandardFrobeniusCharacterValue");

# for multivariate polynomial wrt one indeterminate
DeclareOperation("Degree", [IsPolynomial, IsObject]);
DeclareOperation("Indets", [IsObject]);

# efficient square roots in finite fields (works also for GF(q))
DeclareOperation("FFSqrt", [IsField and IsFinite, IsMultiplicativeElement]);
DeclareAttribute("FFSqrtContext", IsField and IsFinite);
DeclareOperation("FFSqrtContext", [IsField and IsFinite, IsString]);
DeclareGlobalFunction("FFSqrtTSData");
DeclareGlobalFunction("FFSqrtCipolla");
DeclareGlobalFunction("FFSqrtCipollaBits");




