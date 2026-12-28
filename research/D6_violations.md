# D6. Breaking the rule locally: gauge or particle?

## The idea

A certified marking has no freedom: the tiling is one hierarchy. Everything a physical model needs beyond a ground state
is in what happens when the rule is broken somewhere. Two cases, and they lead to different theories.

- **Free changes.** If a tile's frame can be changed with no contact leaving P\*, the tiling has local degrees of freedom
  that the certificate did not count (it counts tilings, and a re-framed tiling is another tiling). By uniqueness of the
  hierarchy there should be none inside one marking. Between markings there are: the certified assignments differ by a
  three-cycle or a Klein element on single children.
- **Priced changes.** If every change puts some contacts outside P\*, the number of broken contacts is an energy, and the
  cheapest changes are the excitations.

## Questions

1. **The price list.** In a level-3 patch of the first class, take an interior tile and give it each of the other 191
   frames in turn (only 11 keep its cells; the others need neighbours moved, so start with those 11). How many of its
   contacts leave P\*? Is the least price the same for every tile, or does it depend on the tile's place in the hierarchy
   (which child of which child)?
2. **Pairs.** Re-frame two touching tiles together. Is there a pair change cheaper than two single ones? A bound state.
3. **Lines and walls.** Re-frame all tiles of one supertile by the freedom of its child type (the three-cycle or Klein
   element by which two certified assignments differ). That is a region tiled by marking B inside a tiling by marking A.
   The broken contacts are on its surface. Is the price proportional to the surface, and does it depend on the
   orientation of the surface relative to the split {0, 1} | {2, 3}?
4. **Are the markings one theory or many?** If a region of marking B inside A costs nothing at the surface, A and B are
   locally the same rule and the 2 × 10^7 assignments are a gauge. If it costs in proportion to the surface, they are
   phases, and their walls are objects with a tension.

## First computation

Questions 1 and 3 on a level-3 patch with `cert3.Rules.pair_ok` and the P\* of two classes that differ in one child.
Half a day. In three dimensions the same with the three solutions: the wall between two of them is the wall between two
states of the register, whose price per face is the face law of the other repository. That is the check.

## Ends if

Every change costs a number of contacts that does not depend on what was changed or where. Then violations carry no
structure, and the rule is a constraint without excitations.

## What it would give

For D2: the price of a wall is the price of the mismatch a hinge forces. For D1: whether the class is a parameter. For
the matter question of `toymodel_v21` (energy was not a source of curvature of one sign for free fermions): excitations
with types, of which some may be sourced by curvature of one sign because the frame around them turns one way.

## Not read

Defects in quasicrystals and matching-rule violations (phasons); the classification of defects by homotopy. Named only.
