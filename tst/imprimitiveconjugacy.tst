gap> START_TEST("imprimitiveconjugacy");
gap> LoadPackage("irredsol", "", false);
true
gap> SetInfoLevel(InfoIrredsol, 0);
gap> rs := RandomSource(IsMersenneTwister, 1);;
gap> randomConjugate := function(n, q, k)
>        local x;
>        x := RandomInvertibleMat(rs, n, GF(q));
>        return Group(List(
>            GeneratorsOfGroup(IrreducibleSolubleMatrixGroup(n, q, 1, k)),
>            g -> g^x));
>    end;;

# groups which are small compared to GL(2, 16) wr S_2
gap> G := randomConjugate(4, 16, 254);;
gap> H := IrreducibleSolubleMatrixGroup(4, 16, 1, 254);; Size(H);
612
gap> G^ConjugatingMatImprimitiveOrFail(G, H, 2, GF(16)).mat = H;
true
gap> G := randomConjugate(4, 16, 221);;
gap> info := RecognitionIrreducibleSolubleMatrixGroup(G, true, true, false);;
gap> info.id; Size(info.group);
[ 4, 16, 1, 221 ]
11560
gap> G^info.mat = info.group;
true

# Compare all imprimitive library groups with the same order and minimal block
# dimension; no two of them are conjugate. In GL(4, 3), some conjugating matrices
# have to induce an outer automorphism on the group induced on a block.
gap> wrongResults := function(n, q)
>        local groups, wrong, G, H, k, l, d, x;
>        groups := List(IndicesIrreducibleSolubleMatrixGroups(n, q, 1),
>            k -> IrreducibleSolubleMatrixGroup(n, q, 1, k));
>        groups := Filtered(groups, H -> MinimalBlockDimensionOfMatrixGroup(H) < n);
>        wrong := [];
>        for k in [1..Length(groups)] do
>            d := MinimalBlockDimensionOfMatrixGroup(groups[k]);
>            G := randomConjugate(n, q, IdIrreducibleSolubleMatrixGroup(groups[k])[4]);
>            for l in [1..Length(groups)] do
>                H := groups[l];
>                if Size(H) = Size(G) and MinimalBlockDimensionOfMatrixGroup(H) = d then
>                    x := ConjugatingMatImprimitiveOrFail(G, H, d, GF(q));
>                    if (x <> fail) <> (k = l) or x <> fail and G^x.mat <> H then
>                        Add(wrong, [k, l]);
>                    fi;
>                fi;
>            od;
>        od;
>        return wrong;
>    end;;
gap> wrongResults(2, 5);
[  ]
gap> wrongResults(3, 4);
[  ]
gap> wrongResults(4, 3);
[  ]

#
gap> STOP_TEST("imprimitiveconjugacy");
