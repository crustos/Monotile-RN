# D3. No isotropy in the rule, every orientation in the tiling: where is time?

## Two exact facts that pull against each other

- **Exact (`toymodel_v17` S12).** No homochiral N = 4 frame assignment is invariant under a three-cycle of the axes. The
  symmetry group of any marking is a 2-group. The 72 certified assignments are invariant under the transposition (0 1) and
  under nothing else (the families with a larger group all fail): the rule distinguishes the pair of axes {0, 1} from
  the pair {2, 3}.
- **Exact (`first_facts.py`).** The child frames of each of the 36 classes generate all 192 rotations of the 4-cube. Every
  orientation of the tile occurs in the tiling.

So no rule can treat three axes alike, and yet the tiling it forces contains the tile in every orientation. In three
dimensions the same holds (the rule has a transposition; the frames generate all 24 rotations).

## Questions

1. **Frequencies.** Is the tile equidistributed over the 192 orientations? The frame of a tile is a product h_1 ... h_n of
   child frames; the frequencies are the fixed vector of a 192 × 192 matrix. If the walk is aperiodic they are uniform and
   the tiling is statistically invariant under all rotations of the 4-cube although its rule is not.
2. **What survives of the 2 + 2 split?** Pair statistics: for touching tiles, the distribution of the direction of contact
   relative to each tile's own axes 0, 1 and 2, 3. If the rule's distinction between the pairs is visible in local
   statistics measured in a tile's own frame, each tile carries a local 2 + 2 structure that turns from tile to tile.
3. **Is there a 3 + 1?** A marking with a distinguished single axis would have to break (0 1). The many unsymmetric
   certified assignments around the 72 (`n4/README.md`) are where to look: does any have a child structure in which one
   axis is singled out, for instance all frames of children with v_3 = 0 fixing axis 3?
4. **Time as the scale direction instead** (D5): the hierarchy has one more direction than the tiling, the level. That
   direction is ordered and one-dimensional for every marking.

## First computation

The 192 × 192 matrix of question 1 and its spectrum: one screen of code. The second eigenvalue says how many levels it
takes for a patch to forget an orientation. Then the pair statistics of question 2 on a level-3 patch.

## Ends if

All four axes are statistically alike at every level measured and nothing local, in any tile's own frame, tells one axis
or one pair from the others. Then the marking carries no signature and time has to come from elsewhere (D4, D5).

## Why it matters for gravity

A model on a hypercubic lattice has the rotations of the 4-cube as a symmetry by construction and has to break one axis by
hand to get a time. Here the rule breaks the symmetry and the tiling restores it statistically. If a local 2 + 2 or 3 + 1
structure survives in each tile's own frame, it is a field of local frames with a signature-like datum, which is what a
Lorentzian geometry is, and not a preferred global axis.

## Not read

Statistical symmetry of quasicrystals and of substitution tilings (the pinwheel is the standard example of a tiling with
more symmetry in its statistics than in its rule). Named only.
