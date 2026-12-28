# D10. What gravity cannot see: markings as internal states

## The observation

Two different certified markings of the same bare tiling have the same cells: the cells of the children do not depend on
the frames. So they have the same mass density, if the marks carry no mass.

`toymodel_v18` built its reduction rules on the mass density: the energy E_Δ of the difference between two branches'
mass distributions sets how fast a superposition of them is reduced, and the same constant G sets the clock, the fall
and the coupling. For two markings of one tiling that difference is zero.

**Argument.** Under any rule in which gravity couples to where the cells are, a superposition of markings is not
reduced, does not source a different field in its branches, and reads the same clock. The marking is invisible to
gravity. The unproved step is the premise in the first paragraph: that a mark is not itself a displacement of mass. For
a frame marking realised by bumps and dents on the faces it is one, of the size of the bumps.

## What that would make the marking

A degree of freedom that gravity does not see and that is nevertheless constrained locally by contacts (D8: a single
tile's mark is fixed by its neighbours; D6: a region of another marking costs contacts at its wall). That is the
position that matter and gauge fields have relative to geometry. In three dimensions the corresponding object is known:
the three fillings of a block (`first_facts.py`: exactly 3 under P\*) are the director of the cube-complex register, and
they share their cells.

## Questions

1. **How much is there?** D1's count: the number of markings of a block of fixed cells. In 3D it is 3. In 4D it is large.
   The logarithm is the number of internal bits per 4-cube that gravity, in this sense, cannot see.
2. **Does the realisation matter?** Realise the frames of the 3D tile by Tsiokos' actual decoration and compute E_Δ
   between two fillings of a block with v18's kernel. Is it zero, or small compared with the E_Δ of moving a tile? v18
   found E_Δ = 4 G q² R with R near 0.15 for pairs of tilings that differ in their cells.
3. **What does see it?** Contacts. A field that couples to the kind of contact (D7, question 2) is sourced differently
   by two markings. So there is a second "charge", conserved by the rule, with its own force law, and gravity is blind
   to it. Whether its walls carry energy of one sign is D6.
4. **Superpositions that last.** v18 S12 found that the superposition of tilings of its gauged register lasts about 5/G
   whatever G is. With E_Δ = 0 the corresponding time here is infinite: a protected quantum number, as long as nothing
   breaks a contact.

## First computation

Question 2, in three dimensions, with `t18_pair_energy.py` and the three fillings of one block. Half a day, most of it in
writing Tsiokos' decoration as a mass distribution.

## Ends if

E_Δ between two markings of the same cells is of the same order as E_Δ between tilings that differ in their cells. Then
the marks are as heavy as the tiles and the distinction made here is empty for any physical realisation.

## Not read

Diósi (1989), Penrose (1996, 2014) for the reduction criterion; checked sources are listed in `toymodel_v18`. Nothing
new opened for this note.
