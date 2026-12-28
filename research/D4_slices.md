# D4. Slices: rigid space, loose time?

## The observation

In three dimensions exactly 3 frame assignments pass C1, one orbit (Theorem B of the paper; confirmed with an offset
supertile as the failure of each of the other 726). In four dimensions, around the 72, about 2 × 10^7 pass C1 in one
neighbourhood, and all 60 that were put through C2 and C3 passed. Three dimensions are rigid; four are not.

**Hypothesis.** The freedom in four dimensions is the freedom of how three-dimensional rigid pieces are stacked along the
fourth axis. If so, a marked 4D tiling is a sequence of 3D structures with a choice at each step: a history.

## What is known

- **Exact (`toymodel_v17` S4).** A layer of the bare 4D hierarchy along an axis is a tiling of 3-space by chairs and
  2×2×2 cubes: a 4-chair has a 3-chair layer and a full layer. No layer is free of cubes; the best layers have 8 chairs
  to 1 cube. So a slice of the 4D tiling is not a Chair44 tiling.
- **Exact.** The suspension of the 3D solution fails C1 (the paper). So the 4D rule is not "the 3D rule in each layer".
- **Exact.** The freedom found among the certified assignments is per child: a three-cycle for children with |v| = 1 or 3,
  a Klein element for children with |v| = 2. In three dimensions the same three-cycle, applied to all children at once,
  permutes the three solutions.

## Questions

1. Take a certified 4D tiling and one layer of it along axis a. Each 4-chair that meets the layer in a 3-chair gives that
   3-chair a frame (the restriction of its own, when the frame maps the layer's axis to itself up to sign). Are the
   contacts between those 3-chairs in some closed 3D set, that is, in P\*_3 of one of the three solutions?
2. If yes for some layers: which, and does the solution (the trit) change from layer to layer? A trit per layer that
   changes along the fourth axis is a director field in time.
3. Which axis? The rule has the split {0, 1} | {2, 3}. Layers along an axis of one pair may behave differently from
   layers along the other.
4. The cubes in a layer are where a 4-chair shows its full side. Are they the places where the 3D rule is allowed to
   break?

## First computation

A level-3 patch (4096 tiles) of the first class; its 16 layers along each axis; the induced 3D poses of touching 3-chairs;
membership in the three P\*_3. An afternoon.

## Ends if

No layer along any axis has its chair-chair contacts inside any of the three closed 3D sets, even away from the cubes.
Then the 4D rule is not built from the 3D one and the hypothesis is dead.

## What it would give

A reading of the 4D tiling as a foliated history without choosing the foliation by hand (the rule's own split would
choose it), and a candidate for what the engine's slices should have been: not arbitrary cubulated spheres but
chair-and-cube tilings joined by the 4D rule.

## Not read

Causal dynamical triangulations for the role of a foliation (cited in the other repository). Nothing else.
