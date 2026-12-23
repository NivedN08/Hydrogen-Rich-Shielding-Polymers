# How each lead could be made

These are proposed routes based on known types of reaction. Nobody has tried them, and a synthetic chemist should review them before any lab work. The drawn repeat unit is one way the monomers can join. In many leads they can join either way round, so a real chain would be a mix. This page is written by `polyshield.leads compare` from [`results/lead_routes.json`](results/lead_routes.json).

A program joins each set of monomers and confirms that they give the intended polymer, with room for its bonds whichever way round the units join. It does not check the steps that make the monomers. Every starting compound links to its PubChem entry, which shows that it is known, not that a shop sells it.

- **Suzuki coupling** joins rings through a bromide or triflate on one side and a boronic acid on the other ([example](https://doi.org/10.1002/marc.200900063)). The boronic acid can also be its ester.
- **Nickel coupling** joins rings that both carry a bromide or triflate ([example](https://doi.org/10.1021/ma00032a031)).
- **Amide formation** joins an amine to an acid ([example](https://doi.org/10.1002/pol.1975.170130609)) or an acid chloride.

## L1

`*c1ccc(-c2ccc(*)c(-c3ccc(C(C)(C)C)cc3)c2C)c(C)c1C`

**Joined by:** Suzuki coupling

**Monomer 1** `Cc1c(B(O)O)ccc(B(O)O)c1C`

From [1,4-dibromo-2,3-dimethylbenzene](https://pubchem.ncbi.nlm.nih.gov/compound/12100427).

1. Turn both bromides into boronic acids

**Monomer 2** `Cc1c(Br)ccc(Br)c1-c2ccc(C(C)(C)C)cc2`

From [2-bromo-6-nitrotoluene](https://pubchem.ncbi.nlm.nih.gov/compound/123537), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Couple with 4-tert-butylphenylboronic acid
2. Reduce the nitro group to an amine
3. Brominate opposite the amine
4. Replace the amine with bromine

**Watch out:** Some bromine goes to the wrong place in monomer 2's third step, so the right product must be separated.

## L2

`*c1ccc(C2(c3ccc(*)cc3)CCC(c3ccc(C(C)(C)C)cc3)C2)cc1`

**Joined by:** Nickel coupling

**Monomer** `c1cc(OS(=O)(=O)C(F)(F)F)ccc1C1(c2ccc(OS(=O)(=O)C(F)(F)F)cc2)CCC(c2ccc(C(C)(C)C)cc2)C1`

From [2-cyclopentenone](https://pubchem.ncbi.nlm.nih.gov/compound/13588), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320), [phenol](https://pubchem.ncbi.nlm.nih.gov/compound/996).

1. Add 4-tert-butylphenylboronic acid to the double bond
2. Join two phenols at the ketone carbon
3. Turn both phenols into triflates

## L3

`*c1cc(-c2ccc(C(C)(C)C)cc2)cc(-c2cc(C)c(*)c(C)c2C)c1`

**Joined by:** Suzuki coupling

**Monomer 1** `OB(O)c1cc(B(O)O)cc(-c2ccc(C(C)(C)C)cc2)c1`

From [1,3,5-tribromobenzene](https://pubchem.ncbi.nlm.nih.gov/compound/12279), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Couple with 4-tert-butylphenylboronic acid once
2. Turn both bromides into boronic acids

**Monomer 2** `Cc1cc(Br)c(C)c(C)c1Br`

From [1,4-dibromo-2,3,5-trimethylbenzene](https://pubchem.ncbi.nlm.nih.gov/compound/59929166).

No steps: this is the starting compound.

**Watch out:** Adding one ring to tribromobenzene also gives products with two or three, which must be separated.

## L4

`*c1ccc(-c2cc(*)c(C)c(C)c2C)cc1-c1ccc(C(C)(C)C)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `Brc1ccc(Br)c(-c2ccc(C(C)(C)C)cc2)c1`

From [1,4-dibromo-2-iodobenzene](https://pubchem.ncbi.nlm.nih.gov/compound/13406348), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Couple with 4-tert-butylphenylboronic acid at the iodine

**Monomer 2** `Cc1c(B(O)O)cc(B(O)O)c(C)c1C`

From [1,5-dibromo-2,3,4-trimethylbenzene](https://pubchem.ncbi.nlm.nih.gov/compound/12455987).

1. Turn both bromides into boronic acids

## L5

`*Nc1ccc(C2(c3ccc(C(*)=O)cc3)CCC(C(C)(C)C)C2)cc1C`

**Joined by:** Amide formation

**Monomer** `Cc1cc(C2(c3ccc(C(=O)O)cc3)CCC(C(C)(C)C)C2)ccc1N`

From [3-tert-butylcyclopentanone](https://pubchem.ncbi.nlm.nih.gov/compound/316769), [1,4-dibromobenzene](https://pubchem.ncbi.nlm.nih.gov/compound/7804), [o-toluidine](https://pubchem.ncbi.nlm.nih.gov/compound/7242).

1. Add 4-bromophenyl to the ketone
2. Join o-toluidine at the same carbon
3. Replace the bromine with a nitrile
4. Hydrolyze the nitrile to the acid

## L6

`*c1ccc(C2(c3ccc(-c4cc(*)c(C)c(C)c4C)cc3)CCCCC2)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `c1cc(OS(=O)(=O)C(F)(F)F)ccc1C1(c2ccc(OS(=O)(=O)C(F)(F)F)cc2)CCCCC1`

From [bisphenol Z](https://pubchem.ncbi.nlm.nih.gov/compound/232446).

1. Turn both phenols into triflates

**Monomer 2** `Cc1c(B(O)O)cc(B(O)O)c(C)c1C`

From [1,5-dibromo-2,3,4-trimethylbenzene](https://pubchem.ncbi.nlm.nih.gov/compound/12455987).

1. Turn both bromides into boronic acids

## L7

`*c1ccc(-c2ccc(-c3ccc(C4(c5ccc(C(C)(C)C)cc5)CC(*)CC(C)(C)C4)cc3)cc2)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `OB(O)c1ccc(B(O)O)cc1`

From [1,4-benzenediboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/230478).

No steps: this is the starting compound.

**Monomer 2** `CC1(C)CC(c2ccc(Br)cc2)CC(c2ccc(OS(=O)(=O)C(F)(F)F)cc2)(c2ccc(C(C)(C)C)cc2)C1`

From [5,5-dimethyl-2-cyclohexenone](https://pubchem.ncbi.nlm.nih.gov/compound/138322), [4-bromophenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/79599), [1-bromo-4-tert-butylbenzene](https://pubchem.ncbi.nlm.nih.gov/compound/77595), [phenol](https://pubchem.ncbi.nlm.nih.gov/compound/996).

1. Add 4-bromophenylboronic acid to the double bond
2. Add 4-tert-butylphenyl to the ketone
3. Join phenol at the same carbon
4. Turn the phenol into a triflate

**Watch out:** Use a Grignard reagent for the ketone step. A lithium reagent would attack the bromine.

## L8

`*c1ccc(C2(c3ccc(*)c(-c4ccc(C(C)(C)C)cc4)c3C)CCC2)cc1`

**Joined by:** Nickel coupling

**Monomer** `c1cc(OS(=O)(=O)C(F)(F)F)ccc1C1(c2ccc(OS(=O)(=O)C(F)(F)F)c(-c3ccc(C(C)(C)C)cc3)c2C)CCC1`

From [2-bromo-3-methylphenol](https://pubchem.ncbi.nlm.nih.gov/compound/265090), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320), [cyclobutanone](https://pubchem.ncbi.nlm.nih.gov/compound/14496), [phenol](https://pubchem.ncbi.nlm.nih.gov/compound/996).

1. Couple with 4-tert-butylphenylboronic acid
2. Brominate opposite the OH group
3. Swap the bromine for lithium and add the ring to cyclobutanone
4. Join phenol at the same carbon, in cool, mild acid
5. Turn both phenols into triflates

**Watch out:** The route uses all five steps.

## L9

`*C(=O)Nc1ccc(C2(c3ccc(*)cc3)CCCCCC(CC)C2)cc1`

**Joined by:** Amide formation

**Monomer** `CCC1CCCCCC(c2ccc(N)cc2)(c2ccc(C(=O)O)cc2)C1`

From [2-cyclooctenone](https://pubchem.ncbi.nlm.nih.gov/compound/137176), [bromoethane](https://pubchem.ncbi.nlm.nih.gov/compound/6332), [1,4-dibromobenzene](https://pubchem.ncbi.nlm.nih.gov/compound/7804), [aniline](https://pubchem.ncbi.nlm.nih.gov/compound/6115).

1. Add ethyl to the double bond
2. Add 4-bromophenyl to the ketone
3. Join aniline at the same carbon
4. Replace the bromine with a nitrile
5. Hydrolyze the nitrile to the acid

**Watch out:** The route uses all five steps. The eight-membered ring may form a double bond instead of joining, so the yield may be low.

## L10

`*c1ccc(-c2ccc(-c3cc(*)c(C)c(C(C)C)c3C)c(-c3ccc(C(C)(C)C)cc3)c2C)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `Cc1c(Br)ccc(Br)c1-c2ccc(C(C)(C)C)cc2`

From [2-bromo-6-nitrotoluene](https://pubchem.ncbi.nlm.nih.gov/compound/123537), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Couple with 4-tert-butylphenylboronic acid
2. Reduce the nitro group to an amine
3. Brominate opposite the amine
4. Replace the amine with bromine

**Monomer 2** `CC(C)c1c(C)c(B(O)O)cc(-c2ccc(B(O)O)cc2)c1C`

From [2-isopropyl-1,3-dimethylbenzene](https://pubchem.ncbi.nlm.nih.gov/compound/10236015), [4-hydroxyphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734360).

1. Brominate beside both methyl groups
2. Couple with 4-hydroxyphenylboronic acid once
3. Turn the phenol into a triflate
4. Turn the bromide and triflate into boronic acids

**Watch out:** Some bromine goes to the wrong place in monomer 1's third step, so the right product must be separated. In monomer 2, the coupling has to stop after one bromine.

## L11

`*Nc1ccc(C2(c3ccc(C(*)=O)cc3)CCC(C(C)C)C2)cc1-c1ccc(C(C)(C)C)cc1`

**Joined by:** Amide formation

**Monomer** `CC(C)C1CCC(c2ccc(C(=O)O)cc2)(c2ccc(N)c(-c3ccc(C(C)(C)C)cc3)c2)C1`

From [3-isopropylcyclopentanone](https://pubchem.ncbi.nlm.nih.gov/compound/12570572), [1,4-dibromobenzene](https://pubchem.ncbi.nlm.nih.gov/compound/7804), [4'-tert-butylbiphenyl-2-amine](https://pubchem.ncbi.nlm.nih.gov/compound/16768771).

1. Add 4-bromophenyl to the ketone
2. Join 4'-tert-butylbiphenyl-2-amine at the same carbon
3. Replace the bromine with a nitrile
4. Hydrolyze the nitrile to the acid

## L12

`*Nc1ccc(C2(c3ccc(C(*)=O)cc3)CCC(C)(C)C2)cc1C(C)(C)C`

**Joined by:** Amide formation

**Monomer** `CC1(C)CCC(c2ccc(C(=O)O)cc2)(c2ccc(N)c(C(C)(C)C)c2)C1`

From [3,3-dimethylcyclopentanone](https://pubchem.ncbi.nlm.nih.gov/compound/643102), [1,4-dibromobenzene](https://pubchem.ncbi.nlm.nih.gov/compound/7804), [2-tert-butylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/80574).

1. Add 4-bromophenyl to the ketone
2. Join 2-tert-butylaniline at the same carbon
3. Replace the bromine with a nitrile
4. Hydrolyze the nitrile to the acid

**Watch out:** The amine beside a tert-butyl group reacts slowly. Hydrolyze the nitrile with base, because hot strong acid can strip that group.

## L13

`*c1ccc(-c2cc(*)c(C)c(C)c2-c2ccc(C(C)(C)C)cc2)c(C)c1`

**Joined by:** Suzuki coupling

**Monomer 1** `Cc1cc(B(O)O)ccc1B(O)O`

From [2,5-dibromotoluene](https://pubchem.ncbi.nlm.nih.gov/compound/12006).

1. Turn both bromides into boronic acids

**Monomer 2** `Cc1c(C)c(-c2ccc(C(C)(C)C)cc2)c(Br)cc1Br`

From [4,6-dibromo-2,3-dimethylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/2774626), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Replace the amine with iodine
2. Couple with 4-tert-butylphenylboronic acid at the iodine

**Watch out:** The iodine is crowded, so its coupling will be slow.

## L14

`*C(=O)Nc1ccc(C2(c3ccc(*)cc3)CCCCCCC2)cc1C(C)(C)C`

**Joined by:** Amide formation

**Monomer** `O=C(O)c1ccc(C2(c3ccc(N)c(C(C)(C)C)c3)CCCCCCC2)cc1`

From [cyclooctanone](https://pubchem.ncbi.nlm.nih.gov/compound/10403), [1,4-dibromobenzene](https://pubchem.ncbi.nlm.nih.gov/compound/7804), [2-tert-butylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/80574).

1. Add 4-bromophenyl to the ketone
2. Join 2-tert-butylaniline at the same carbon
3. Replace the bromine with a nitrile
4. Hydrolyze the nitrile to the acid

**Watch out:** The amine beside a tert-butyl group reacts slowly. Hydrolyze the nitrile with base, because hot strong acid can strip that group. The eight-membered ring may form a double bond instead of joining.

## L15

`*c1cc(C)c(-c2cc(C)c(*)cc2-c2ccc(C(C)(C)C)cc2)cc1C`

**Joined by:** Suzuki coupling

**Monomer 1** `Cc1cc(B(O)O)c(C)cc1B(O)O`

From [2,5-dibromo-p-xylene](https://pubchem.ncbi.nlm.nih.gov/compound/66175).

1. Turn both bromides into boronic acids

**Monomer 2** `Cc1cc(Br)c(-c2ccc(C(C)(C)C)cc2)cc1Br`

From [1,4-dibromo-2-iodo-5-methylbenzene](https://pubchem.ncbi.nlm.nih.gov/compound/14493511), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Couple with 4-tert-butylphenylboronic acid at the iodine

## L16

`*c1ccc(C(C)(C)c2cc(C)c(NC(=O)c3cc(*)cc(C(C)(C)C)c3)c(C)c2C)cc1`

**Joined by:** Suzuki coupling

**Monomer** `Cc1cc(C(C)(C)c2ccc(Br)cc2)c(C)c(C)c1NC(=O)c1cc(Br)cc(C(C)(C)C)c1`

From [2-(4-bromophenyl)propan-2-ol](https://pubchem.ncbi.nlm.nih.gov/compound/12681920), [2,3,6-trimethylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/11958947), [3-bromo-5-tert-butylbenzoic acid](https://pubchem.ncbi.nlm.nih.gov/compound/21088299).

1. Join the alcohol and the amine's ring
2. Form the amide
3. Turn both bromides of half of it into boronic acids

**Watch out:** The first step joins beside a methyl group. It will be slow and can reverse in hot acid.

## L17

`*c1ccc(-c2cc(*)c(-c3ccc(C(C)(C)C)cc3)c(C(C)C)c2)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `OB(O)c1ccc(B(O)O)cc1`

From [1,4-benzenediboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/230478).

No steps: this is the starting compound.

**Monomer 2** `CC(C)c1cc(Br)cc(Br)c1-c2ccc(C(C)(C)C)cc2`

From [2,4-dibromo-6-isopropylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/13218908), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Replace the amine with iodine
2. Couple with 4-tert-butylphenylboronic acid at the iodine

**Watch out:** The iodine is crowded, so some coupling may happen at a bromine instead.

## L18

`*c1cc(C(=O)Nc2ccc(-c3cc(*)c(-c4ccc(C(C)(C)C)cc4)c(C)c3)c(C)c2C)cc(C(C)(C)C)c1C`

**Joined by:** Suzuki coupling

**Monomer 1** `Cc1c(B(O)O)cc(C(=O)Nc2ccc(B(O)O)c(C)c2C)cc1C(C)(C)C`

From [3-tert-butyl-4-methylbenzoic acid](https://pubchem.ncbi.nlm.nih.gov/compound/57704816), [4-bromo-2,3-dimethylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/23436909).

1. Brominate beside the methyl group
2. Form the amide
3. Turn both bromides into boronic acids

**Monomer 2** `Cc1cc(Br)cc(Br)c1-c2ccc(C(C)(C)C)cc2`

From [2,4-dibromo-6-methylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/458688), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Replace the amine with iodine
2. Couple with 4-tert-butylphenylboronic acid at the iodine

**Watch out:** Bromination may knock off some tert-butyl groups. The iodine in monomer 2 is crowded.

## L19

`*c1cc(-c2ccc(-c3cc(*)c(C)c(C)c3)cc2C(C)C)c(C)cc1-c1ccc(C(C)(C)C)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `Cc1cc(-c2ccc(C(C)(C)C)cc2)c(B(O)O)cc1B(O)O`

From [2,4-dibromo-5-methylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/817220), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Replace the amine with iodine
2. Couple with 4-tert-butylphenylboronic acid at the iodine
3. Turn both bromides into boronic acids

**Monomer 2** `Cc1cc(-c2ccc(OS(=O)(=O)C(F)(F)F)c(C(C)C)c2)cc(OS(=O)(=O)C(F)(F)F)c1C`

From [4-bromo-2-isopropylphenol](https://pubchem.ncbi.nlm.nih.gov/compound/14793482), [5-bromo-2,3-dimethylphenol](https://pubchem.ncbi.nlm.nih.gov/compound/18629345).

1. Turn the first bromide into a boronic acid
2. Couple the two
3. Turn both phenols into triflates

## L20

`*c1cc(-c2ccc(-c3ccc(*)c(C)c3C)cc2C(C)(C)C)ccc1C`

**Joined by:** Suzuki coupling

**Monomer 1** `Cc1c(B(O)O)ccc(B(O)O)c1C`

From [1,4-dibromo-2,3-dimethylbenzene](https://pubchem.ncbi.nlm.nih.gov/compound/12100427).

1. Turn both bromides into boronic acids

**Monomer 2** `Cc1ccc(-c2ccc(OS(=O)(=O)C(F)(F)F)cc2C(C)(C)C)cc1OS(=O)(=O)C(F)(F)F`

From [4-bromo-3-tert-butylphenol](https://pubchem.ncbi.nlm.nih.gov/compound/10998772), [3-hydroxy-4-methylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/4187664).

1. Couple the two
2. Turn both phenols into triflates

**Watch out:** The coupling beside the tert-butyl group needs a very active catalyst.

## L21

`*c1ccc(C2(C)CCc3cc(-c4cc(*)c(-c5ccc(C(C)(C)C)cc5)cc4C(C)(C)C)ccc32)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `CC1(c2ccc(B(O)O)cc2)CCc2cc(B(O)O)ccc21`

From [5-bromo-1-indanone](https://pubchem.ncbi.nlm.nih.gov/compound/520695), [phenol](https://pubchem.ncbi.nlm.nih.gov/compound/996).

1. Add methyl to the ketone
2. Join phenol at the same carbon
3. Turn the phenol into a triflate
4. Turn the bromide and triflate into boronic acids

**Monomer 2** `CC(C)(C)c1cc(-c2ccc(C(C)(C)C)cc2)c(Br)cc1Br`

From [4-bromo-3-tert-butylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/21508122), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Brominate beside the amine
2. Replace the amine with iodine
3. Couple with 4-tert-butylphenylboronic acid at the iodine

**Watch out:** The alcohol made in the first step can lose water and pair up. The chain-forming bromine is beside a tert-butyl group, which may keep chains short.

## L22

`*c1ccc(C2(c3ccc(*)cc3)CC(C(C)C)C2)cc1`

**Joined by:** Nickel coupling

**Monomer** `CC(C)C1CC(c2ccc(OS(=O)(=O)C(F)(F)F)cc2)(c2ccc(OS(=O)(=O)C(F)(F)F)cc2)C1`

From [3-isopropylcyclobutanone](https://pubchem.ncbi.nlm.nih.gov/compound/13485108), [4-bromoanisole](https://pubchem.ncbi.nlm.nih.gov/compound/7730), [phenol](https://pubchem.ncbi.nlm.nih.gov/compound/996).

1. Add 4-methoxyphenyl to the ketone
2. Join phenol at the same carbon
3. Free the methoxy group to a phenol
4. Turn both phenols into triflates

**Watch out:** No seller was found for the starting ketone. Adding two phenols to it directly might save two steps.

## L23

`*c1cc(-c2ccc(C(C)(C)C)cc2)cc(-c2ccc(-c3cc(*)c(C)c(C)c3)cc2C(C)(C)C)c1`

**Joined by:** Suzuki coupling

**Monomer 1** `OB(O)c1cc(B(O)O)cc(-c2ccc(C(C)(C)C)cc2)c1`

From [1,3,5-tribromobenzene](https://pubchem.ncbi.nlm.nih.gov/compound/12279), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Couple with 4-tert-butylphenylboronic acid once
2. Turn both bromides into boronic acids

**Monomer 2** `Cc1cc(-c2ccc(OS(=O)(=O)C(F)(F)F)c(C(C)(C)C)c2)cc(OS(=O)(=O)C(F)(F)F)c1C`

From [2-tert-butyl-4-(pinacolboronate)phenol](https://pubchem.ncbi.nlm.nih.gov/compound/72219366), [5-bromo-2,3-dimethylphenol](https://pubchem.ncbi.nlm.nih.gov/compound/18629345).

1. Couple the two
2. Turn both phenols into triflates

**Watch out:** Adding one ring to tribromobenzene also gives products with two or three, which must be separated. A triflate beside a tert-butyl group may keep chains short.

## L24

`*c1ccc(-c2cc(C(C)(C)C)c(-c3cc(C)c(*)c(C)c3)cc2-c2ccc(C(C)(C)C)cc2)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `Cc1cc(B(O)O)cc(C)c1-c1ccc(B(O)O)cc1`

From [4-bromo-3,5-dimethylphenol](https://pubchem.ncbi.nlm.nih.gov/compound/81970), [4-hydroxyphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734360).

1. Couple the two
2. Turn both phenols into triflates
3. Turn both triflates into boronic acids

**Monomer 2** `CC(C)(C)c1cc(Br)c(-c2ccc(C(C)(C)C)cc2)cc1Br`

From [3-bromo-4-tert-butylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/423726), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Brominate beside the amine
2. Replace the amine with iodine
3. Couple with 4-tert-butylphenylboronic acid at the iodine

**Watch out:** The chain-forming bromine is beside a tert-butyl group, which may keep chains short.

## L25

`*c1ccc(C2(c3ccc(*)cc3)CC(C3CCCC3)C2)cc1`

**Joined by:** Nickel coupling

**Monomer** `C1CCCC1C1CC(c2ccc(OS(=O)(=O)C(F)(F)F)cc2)(c2ccc(OS(=O)(=O)C(F)(F)F)cc2)C1`

From [3-cyclopentylcyclobutanone](https://pubchem.ncbi.nlm.nih.gov/compound/58227857), [4-bromoanisole](https://pubchem.ncbi.nlm.nih.gov/compound/7730), [phenol](https://pubchem.ncbi.nlm.nih.gov/compound/996).

1. Add 4-methoxyphenyl to the ketone
2. Join phenol at the same carbon
3. Free the methoxy group to a phenol
4. Turn both phenols into triflates

**Watch out:** Adding two phenols to the ketone directly might save two steps.

## L26

`*NC1CCC(NC(=O)c2cc(C(*)=O)cc(C(C)(C)C)c2)CC1`

**Joined by:** Amide formation

**Monomer 1** `NC1CCC(N)CC1`

From [1,4-cyclohexanediamine](https://pubchem.ncbi.nlm.nih.gov/compound/18374).

No steps: this is the starting compound.

**Monomer 2** `CC(C)(C)c1cc(C(=O)Cl)cc(C(=O)Cl)c1`

From [5-tert-butylisophthaloyl dichloride](https://pubchem.ncbi.nlm.nih.gov/compound/11230680).

No steps: this is the starting compound.

**Watch out:** The amine comes in two shapes, cis and trans. A mixture should dissolve better.

## L27

`*c1ccc(-c2c(C)cc(-c3ccc(-c4ccc(*)c(C(C)(C)C)c4)c(C(C)(C)C)c3)cc2C)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `Cc1cc(B(O)O)cc(C)c1-c1ccc(B(O)O)cc1`

From [4-bromo-3,5-dimethylphenol](https://pubchem.ncbi.nlm.nih.gov/compound/81970), [4-hydroxyphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734360).

1. Couple the two
2. Turn both phenols into triflates
3. Turn both triflates into boronic acids

**Monomer 2** `CC(C)(C)c1cc(-c2ccc(OS(=O)(=O)C(F)(F)F)cc2C(C)(C)C)ccc1OS(=O)(=O)C(F)(F)F`

From [4-bromo-3-tert-butylphenol](https://pubchem.ncbi.nlm.nih.gov/compound/10998772), [2-tert-butyl-4-(pinacolboronate)phenol](https://pubchem.ncbi.nlm.nih.gov/compound/72219366).

1. Couple the two
2. Turn both phenols into triflates

**Watch out:** The coupling beside the tert-butyl group needs a very active catalyst. A triflate beside a tert-butyl group may keep chains short.

## L28

`*c1ccc(C(C)(C)c2cc(C)c(NC(=O)c3cc(*)c(C)c(C(C)(C)C)c3)cc2C)cc1`

**Joined by:** Suzuki coupling

**Monomer** `Cc1cc(C(C)(C)c2ccc(Br)cc2)c(C)cc1NC(=O)c1cc(Br)c(C)c(C(C)(C)C)c1`

From [2-(4-bromophenyl)propan-2-ol](https://pubchem.ncbi.nlm.nih.gov/compound/12681920), [2,5-dimethylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/7259), [3-tert-butyl-4-methylbenzoic acid](https://pubchem.ncbi.nlm.nih.gov/compound/57704816).

1. Join the alcohol and the amine's ring
2. Brominate the acid beside its methyl group
3. Form the amide
4. Turn both bromides of half of it into boronic acids

**Watch out:** The first step joins beside a methyl group. It will be slow and can reverse in hot acid. Bromination may knock off some tert-butyl groups.

## L29

`*c1cc(-c2cc(*)c(C)c(CC)c2C)ccc1-c1ccc(C(C)(C)C)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `CCc1c(C)c(B(O)O)cc(B(O)O)c1C`

From [2-ethyl-1,3-dimethylbenzene](https://pubchem.ncbi.nlm.nih.gov/compound/17877).

1. Brominate beside both methyl groups
2. Turn both bromides into boronic acids

**Monomer 2** `Brc1ccc(-c2ccc(C(C)(C)C)cc2)c(Br)c1`

From [2,4-dibromo-1-iodobenzene](https://pubchem.ncbi.nlm.nih.gov/compound/13466725), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320).

1. Couple with 4-tert-butylphenylboronic acid at the iodine

## L30

`*c1ccc(-c2cc(C(=O)Nc3cc(*)c(C(C)(C)C)cc3-c3ccc(C(C)(C)C)cc3)cc(C(C)(C)C)c2)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `OB(O)c1ccc(B(O)O)cc1`

From [1,4-benzenediboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/230478).

No steps: this is the starting compound.

**Monomer 2** `CC(C)(C)c1cc(-c3ccc(C(C)(C)C)cc3)c(NC(=O)c2cc(Br)cc(C(C)(C)C)c2)cc1Br`

From [3-bromo-4-tert-butylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/423726), [4-tert-butylphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734320), [3-bromo-5-tert-butylbenzoic acid](https://pubchem.ncbi.nlm.nih.gov/compound/21088299).

1. Add iodine beside the amine
2. Couple with 4-tert-butylphenylboronic acid at the iodine
3. Form the amide

**Watch out:** The chain-forming bromine is beside a tert-butyl group, which may keep chains short.

## L31

`*c1ccc(-c2ccc(C3(*)CCCCCCCCCCC3)cc2)c(-c2ccc(-c3ccccc3)cc2)c1`

**Joined by:** Nickel coupling

**Monomer** `C1CCCCCCCCCCC1(c1ccc(OS(=O)(=O)C(F)(F)F)cc1)c1ccc(OS(=O)(=O)C(F)(F)F)c(-c2ccc(-c3ccccc3)cc2)c1`

From [cyclododecanone](https://pubchem.ncbi.nlm.nih.gov/compound/13246), [4-bromoanisole](https://pubchem.ncbi.nlm.nih.gov/compound/7730), [2-(4-biphenylyl)phenol](https://pubchem.ncbi.nlm.nih.gov/compound/12654140).

1. Add 4-methoxyphenyl to the ketone
2. Join 2-(4-biphenylyl)phenol at the same carbon
3. Free the methoxy group to a phenol
4. Turn both phenols into triflates

**Watch out:** Acid can swap the rings around, giving by-products, so it should be kept mild.

## L32

`*c1cc(C(=O)Nc2ccc(-c3cc(C)c(*)c(CC)c3)cc2C(C)(C)C)cc(C(C)(C)C)c1`

**Joined by:** Amide formation

**Monomer** `CCc1cc(-c2ccc(N)c(C(C)(C)C)c2)cc(C)c1-c1cc(C(=O)O)cc(C(C)(C)C)c1`

From [2-ethyl-4-iodo-6-methylaniline](https://pubchem.ncbi.nlm.nih.gov/compound/9992797), [2-tert-butyl-4-(pinacolboronate)aniline](https://pubchem.ncbi.nlm.nih.gov/compound/169098569), [3-bromo-5-tert-butylbenzoic acid](https://pubchem.ncbi.nlm.nih.gov/compound/21088299).

1. Replace the amine with bromine
2. Couple with the second compound at the iodine
3. Turn the bromide of the acid into a boronic acid
4. Couple the two

**Watch out:** The amine beside a tert-butyl group reacts slowly.

## L33

`*c1ccc(-c2cc(CC)c(-c3ccc(*)c(C(C)(C)C)c3)cc2C)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `CCc1cc(Br)c(C)cc1Br`

From [1,4-dibromo-2-ethyl-5-methylbenzene](https://pubchem.ncbi.nlm.nih.gov/compound/144761763).

No steps: this is the starting compound.

**Monomer 2** `CC(C)(C)c1cc(B(O)O)ccc1-c1ccc(B(O)O)cc1`

From [4-bromo-3-tert-butylphenol](https://pubchem.ncbi.nlm.nih.gov/compound/10998772), [4-hydroxyphenylboronic acid](https://pubchem.ncbi.nlm.nih.gov/compound/2734360).

1. Couple the two
2. Turn both phenols into triflates
3. Turn both triflates into boronic acids

**Watch out:** The coupling beside the tert-butyl group needs a very active catalyst.

## L34

`*c1ccc(C(C)(C)c2ccc(-c3cc(*)c(C)c(C)c3C)c(C)c2)cc1`

**Joined by:** Suzuki coupling

**Monomer 1** `Cc1c(B(O)O)cc(B(O)O)c(C)c1C`

From [1,5-dibromo-2,3,4-trimethylbenzene](https://pubchem.ncbi.nlm.nih.gov/compound/12455987).

1. Turn both bromides into boronic acids

**Monomer 2** `Cc1cc(C(C)(C)c2ccc(OS(=O)(=O)C(F)(F)F)cc2)ccc1OS(=O)(=O)C(F)(F)F`

From [4-[2-(4-hydroxyphenyl)propan-2-yl]-2-methylphenol](https://pubchem.ncbi.nlm.nih.gov/compound/14389009).

1. Turn both phenols into triflates
