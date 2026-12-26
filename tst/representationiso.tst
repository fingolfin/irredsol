gap> START_TEST("representationiso");
gap> LoadPackage("irredsol", "", false);
true

#
# RepresentationIsomorphism of irreducible soluble groups given by generators;
# it uses RepresentationIsomorphismByLines only for larger groups
#
gap> checkIso := function(G, rep, size)
>        local inv, Q, gens;
>        inv := InverseGeneralMapping(rep);
>        Q := Source(rep);
>        gens := GeneratorsOfGroup(Q);
>        return IsPcGroup(Q) and Size(Q) = size and Size(G) = size
>            and IsSolvableGroup(G)
>            and GroupHomomorphismByImages(Q, Group(GeneratorsOfGroup(G)),
>                gens, List(gens, x -> ImageElm(rep, x))) <> fail
>            and ForAll(GeneratorsOfGroup(G),
>                g -> ImageElm(rep, ImageElm(inv, g)) = g)
>            and ForAll(gens, x -> ImageElm(inv, ImageElm(rep, x)) = x);
>    end;;
gap> checkRep := function(gens, size)
>        local G1, G2;
>        G1 := Group(gens);
>        G2 := Group(gens);
>        return checkIso(G1, RepresentationIsomorphism(G1), size)
>            and checkIso(G2, RepresentationIsomorphismByLines(G2), size);
>    end;;

# groups over their trace fields; many contain nontrivial scalar matrices
gap> for t in [[2, 3], [2, 4], [2, 5], [2, 7], [2, 9], [3, 4], [4, 2], [4, 3]] do
>        for k in IndicesIrreducibleSolubleMatrixGroups(t[1], t[2], 1) do
>            H := IrreducibleSolubleMatrixGroup(t[1], t[2], 1, k);
>            if not checkRep(GeneratorsOfGroup(H), Size(H)) then
>                Print("wrong for ", t, ", ", k, "\n");
>            fi;
>        od;
>    od;

# irreducible groups which are not absolutely irreducible
gap> for t in [[2, 3, 2], [2, 7, 2], [3, 5, 3], [4, 3, 2], [4, 3, 4], [6, 2, 2], [6, 2, 3], [6, 2, 6]] do
>        for k in IndicesIrreducibleSolubleMatrixGroups(t[1], t[2], t[3]) do
>            H := IrreducibleSolubleMatrixGroup(t[1], t[2], t[3], k);
>            if not checkRep(GeneratorsOfGroup(H), Size(H)) then
>                Print("wrong for ", t, ", ", k, "\n");
>            fi;
>        od;
>    od;

# degree 1, the trivial group, and a redundant generating set
gap> checkRep([[[Z(7)^2]]], 3);
true
gap> checkRep([[[Z(7)^0]]], 1);
true
gap> gens := [[[Z(9)^2, 0*Z(3)], [0*Z(3), Z(9)^2]],
>            [[0*Z(3), Z(3)^0], [Z(3)^0, 0*Z(3)]],
>            [[Z(9)^6, 0*Z(3)], [0*Z(3), Z(9)^6]],
>            [[Z(9), 0*Z(3)], [0*Z(3), Z(3)^0]]];;
gap> checkRep(gens, 128);
true

# insoluble and reducible groups
gap> IsSolubleFFEMatrixGroup(Group(GeneratorsOfGroup(GL(2, 5))));
false
gap> IsSolubleFFEMatrixGroup(Group(GeneratorsOfGroup(SL(3, 16))));
false
gap> RepresentationIsomorphismByLines(Group(GeneratorsOfGroup(GL(2, 5))));
fail
gap> IsSolubleFFEMatrixGroup(Group([[Z(5), Z(5)], [0*Z(5), Z(5)^0]]));
true

#
gap> STOP_TEST("representationiso");
