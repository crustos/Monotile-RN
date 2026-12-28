# D7. The contact graph as a geometry without lengths

## The idea

`toymodel_v21` removed lengths: the geometry is a graph, matter lives on its sites, every bond is the same bond. On
3-regular graphs it found no mass for a uniform stretch, curvature as exact counting, a fixed price for curvature, and
no source of one sign. Its graphs were honeycombs with flips, and curvature was a face with other than six sides.

The marked chair gives a different kind of graph, in three and four dimensions, with a rule.

- **Sites:** tiles. **Bonds:** contacts. Each bond carries a relative pose in P\*: 44 kinds in 3D, 215 to 288 in 4D.
- A tile's neighbourhood is one of finitely many: 33 enclosures in 3D of which 15 are live; in 4D 10^5 and more, of
  which those that occur in the tiling are the live ones.
- The graph is not a lattice and not random: it is forced, aperiodic, and its local statistics are exact.

## Questions

1. **Flat case.** Free fermions with H = − adjacency on the contact graph of a 3D patch (level 4: 4096 tiles). Is there
   a Fermi surface or points; a speed; an area law for half a patch? `toymodel_v21` S0 is the template.
2. **Bond labels.** With 44 kinds of bond the hopping can depend on the kind. The rule then gives the matter a
   connection: the rotation part of the relative pose can act on an internal index. That is a lattice gauge field fixed
   by the tiling, flat on R^N (D2), and it is the natural matter coupling here.
3. **What is curvature on this graph?** In v21 it was a face of five or seven sides. Here a candidate is a tile whose
   enclosure is not one of the live ones (a violation, D6), or a hinge of a curved complex (D2). The count of a cut
   beyond such a place, against distance, is v21's S2 on this graph.
4. **The first law.** A packet of energy near a cut: does the count of free bits across the cut answer at the first-law
   value, as on the honeycomb?

## First computation

Question 1: the adjacency matrix of a level-4 patch in 3D with periodic closure (the hierarchy closes on a torus only
approximately; use open boundaries and look at the bulk), its density of states near half filling, and the entropy of
half the patch against the number of bonds cut. A day, reusing `t21_graph.py`.

## Ends if

- there is no area law, or
- the density of states and the entropy are those of a cubic lattice with the same coordination to within the error:
  then the aperiodic order adds nothing at this level and the labels (question 2) are the only new ingredient.

## Why keep it on the list

It is the one direction that plugs straight into the existing programme and its wall. v21 ended with energy not choosing
a sign of curvature. A graph whose bonds carry rotations has a handedness that the honeycomb does not.

## Not read

Electronic structure on quasicrystals and on limit-periodic structures. Named only.
