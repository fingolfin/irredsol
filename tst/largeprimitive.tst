gap> START_TEST("largeprimitive");
gap> LoadPackage("irredsol", "", false);
true
gap> SetInfoLevel(InfoIrredsol, 0);

# a random conjugate of a library group, given by generators only
gap> rs := RandomSource(IsMersenneTwister, 1);;
gap> randomConjugate := function(n, q, k)
>        local x;
>        x := RandomInvertibleMat(rs, n, GF(q));
>        return Group(List(
>            GeneratorsOfGroup(IrreducibleSolubleMatrixGroup(n, q, 1, k)),
>            g -> g^x));
>    end;;

# conjugate primitive groups of order >= 100000
gap> G := randomConjugate(9, 4, 1050);;
gap> H := IrreducibleSolubleMatrixGroup(9, 4, 1, 1050);; Size(H);
279936
gap> x := ConjugatingMatImprimitiveOrFail(G, H, 9, GF(4));;
gap> G^x.mat = H;
true
gap> G := randomConjugate(8, 3, 6030);;
gap> H := IrreducibleSolubleMatrixGroup(8, 3, 1, 6030);; Size(H);
165888
gap> x := ConjugatingMatImprimitiveOrFail(G, H, 8, GF(3));;
gap> G^x.mat = H;
true

# groups of the same order which are not conjugate
gap> H := IrreducibleSolubleMatrixGroup(8, 3, 1, 6070);; Size(H);
165888
gap> ConjugatingMatImprimitiveOrFail(G, H, 8, GF(3));
fail

# the Singer normaliser in GL(2, 256); the assertions in the GAP library, which
# START_TEST enables, would take more than a minute
gap> SetAssertionLevel(0);
gap> G := randomConjugate(2, 256, 41);;
gap> RecognitionIrreducibleSolubleMatrixGroup(G, true, false, false).id;
[ 2, 256, 1, 41 ]

# a semilinear group which acts regularly on 2^20 - 1 vectors, written over
# GF(2), where its commuting algebra is GF(16)
gap> bas := CanonicalBasis(AsVectorSpace(GF(2), GF(16)));;
gap> G := Group(List(GeneratorsOfGroup(randomConjugate(5, 16, 72)),
>        g -> BlownUpMat(bas, g)));;
gap> IdIrreducibleSolubleMatrixGroup(G);
[ 20, 2, 4, 72 ]
gap> Size(G);
1048575
gap> rep := RepresentationIsomorphism(G);; inv := InverseGeneralMapping(rep);;
gap> Size(Source(rep));
1048575
gap> x := Product(GeneratorsOfGroup(G));; ImageElm(rep, ImageElm(inv, x)) = x;
true

#
gap> STOP_TEST("largeprimitive");
