# D11. A mass from the tile: Lockwood's question on the chair

## Where it comes from

J. Lockwood's note (26 December 2026; discussed in `toymodel_v18/LOCKWOOD_MONOTILE_MASS.md`) asks whether geometry can
give a particle its mass: one Majorana mode on each corner, hops with signs and no on-site term, and a gap that comes
from the ratio of two hopping strengths, closing at s/t = 1/2 on the triangular lattice. Its own test list asks for the
same on independent geometries with a clock that is not refitted.

The marked chair is such a geometry, in three and four dimensions, with the hops labelled by the rule.

## What is exact already

- The contact graph: interior tiles touch 7 or 8 others in three dimensions, and 9, 10 or 16 in four (first class;
  `first_facts.py`). Each contact has a kind, an element of P\*.
- **Exact.** Signs taken from the frames alone are a pure gauge on a tiling of flat space. If the sign of the hop between
  tiles i and j is χ(g_i⁻¹ g_j) for a character χ of the rotation group, then it equals χ(g_i) χ(g_j) and is removed by
  redefining the modes. The sign of the permutation of the axes is such a character, in three and in four dimensions (a
  quarter turn is a transposition of two axes with one sign changed). No character gives a flux on flat space.

So a mass cannot come from the frames by a character. It has to come from one of:
1. the kind of contact beyond its rotation part: which panels meet (the translation part of the relative pose);
2. two or more hopping strengths assigned by kind, as s and t are assigned by length in the note;
3. curvature: on a complex with hinges the frames do carry a flux (D2).

## Questions

1. **Classes of contact.** The 44 poses of P\* in 3D fall into classes under the symmetries of the rule. How many? Each
   class can carry its own hopping strength. With two classes there is one ratio, as in the note.
2. **Is there a gap, and where does it close?** H = i Σ t_kind γ_i γ_j on the contact graph of a level-4 patch, with an
   orientation of each bond. Density of states near zero against the ratios. A closing at a rational ratio fixed by the
   tile would be the analogue of s/t = 1/2.
3. **An orientation without a choice.** A Majorana hop needs a direction on each bond. The handedness of the rule (D9)
   may give one: order the two tiles of a contact by a rule that uses only their relative pose and is odd under its
   inverse. Does such a rule exist for every element of P\*, or are some poses their own inverse up to the tile's
   symmetry?
4. **Speed and isotropy.** There is no Bloch momentum. The substitute is the spreading of a packet: is the second moment
   isotropic, and is there one speed? The note's cubic term cos 3θ was the lattice showing through; here the orientations
   are equidistributed (D3) and the corresponding term may average out.
5. **The clock.** v18 S16 put a clock on the note's five classes of edge and found exponents from −1.94 to +1.82. The
   same with the classes of question 1.

## First computation

Questions 1 and 3 are counting on P\* (an hour). Question 2 is one sparse matrix on 4096 tiles (a day with question 4).

## Ends if

- no orientation of the bonds can be defined from the rule alone, and
- with unoriented (complex or real symmetric) hops the density of states has no gap for any ratios of the classes.

Then the chair's contact graph gives no rest energy without an on-site term, and the note's mechanism does not carry over.

## Not read

Lockwood's note itself was read for `toymodel_v18` (its scripts were not run). Kitaev's honeycomb model for Majorana hops
with bond-dependent couplings. Named only.
