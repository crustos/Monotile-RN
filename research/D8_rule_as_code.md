# D8. The rule as a code: fixed bits, free bits and forming

## Where it comes from

`toymodel_v20` (in `spectre-monotile-py`) describes a state by its fixed and free bits, an event as something that fixes
a bit, replaces one, or finds it already known, and the forming of a tiling as a passage from volume to area: what is
free in a formed region sits on its surface. It worked that out for stabilizer states and for the Spectre.

The marked chair gives the same questions a sharper form, because the rule is a list: a contact is in P\* or it is not.

## What is exact already (`first_facts.py`, item 4)

- **Exact.** In a level-3 patch in three dimensions every one of the 225 interior tiles has exactly 1 admissible frame of
  the 3 that keep its cells, given its 7 or 8 neighbours. In four dimensions (first class, level 3) every one of the 1362
  interior tiles has exactly 1 of 12, given its 9, 10 or 16 neighbours.
  So the frame of a tile is a fixed bit: its neighbours know it. Erasing one tile's mark loses nothing.
- **Exact.** H = the number of contacts outside P\* is a sum of terms each on two touching tiles, all of which can be zero
  at once; by the certificate its zero-energy configurations on lattice-registered tilings are exactly the hierarchical
  tilings.

## Questions

1. **How large an erasure is still recoverable?** Erase the marks of all tiles in a ball of radius r (cells kept). How
   many markings of the ball are admissible with the outside? If always 1, the marking is determined by any neighbourhood
   of its complement: no free bits in the bulk at all, at any size.
2. **Erase the tiles, not only the marks.** Remove the tiles of a ball and refill with marked chairs in any positions. In
   three dimensions the bare chair can fill a region in several ways; the marks on the boundary may force one. The number
   of refillings against r is the number of free bits of a hole. v20's forming predicts none for a formed tiling, and a
   surface's worth while it forms.
3. **Forming.** Start from chairs in hierarchical positions with random frames (12 each): 3.58 bits a tile in 4D, 1.58 in
   3D. Apply events "make this tile agree with its neighbours". Does the patch form the certified marking from the inside
   out, and do the wrong contacts that remain lie on walls (D6)? The count of remaining free choices against the size of
   formed domains is v20's volume-to-area statement on this tile.
4. **The quantum version.** The equal superposition of all tilings of a local isomorphism class, as a code space. Every
   finite patch of one tiling of the class occurs in every other, so no local measurement tells them apart; an erased ball
   is restored from its surroundings (questions 1 and 2). What are the logical operators: the choices of child at each
   level (D9)?

## First computation

Question 1 for balls of radius 1 to 4 tiles in a level-3 patch (constraint propagation on at most a few hundred tiles
with 3 or 12 values each). An afternoon.

## Ends if

A ball of bounded size already has more than one admissible marking with the outside fixed. Then the rule has local
free bits and is not a code in this sense; D6's "free changes" is the case that holds, and that is a result for D6.

## Not read

The reading of the Penrose tiling as a quantum error-correcting code (Li and Boyle). Matching rules and local
derivability for substitution tilings (Goodman-Strauss). Named only.
