# D2. Frames as tetrads: the rule on a curved complex

## The idea

A frame marking puts on every tile an element of the hyperoctahedral group: an orthonormal frame with axes along the
lattice. That is a discrete tetrad. The relative pose of two touching tiles, the object the rule P\* is made of, has a
rotation part: a discrete connection on the contact graph. In a tiling of flat R^4 the frames are global, so the product
of the rotation parts around any closed loop is the identity (Exact, by construction).

On a cube complex that is not flat this fails. Around a hinge (a 2-face) of a 4D complex where k ≠ 4 four-cubes meet, a
frame carried around comes back turned by the deficit. So the rule cannot be satisfied everywhere: some contacts near the
hinge must lie outside P\*. The number of forced violations is then a function of the complex.

**Hypothesis.** The least number of contacts outside P\* in a marked tiling of a closed 4D cube complex is a sum over hinges
of a function of their degree. If that function is linear in the deficit (4 − k), the least defect count is the Regge
action of the complex up to a constant, and the rule has produced the Einstein–Hilbert term by counting.

## What is known

- **Exact (3D, other repository).** For Chair44 on closed 3D cube complexes the contacts outside the hierarchy obey a law
  on faces between blocks: equal directors not normal to the face. Curvature enters only through which blocks meet.
  So in 3D the defect count is not simply a function of the hinges; it is a function of the register state. The 3D
  attempt to get an action this way gave a model of directors, not Regge's action.
- **Exact.** A hinge of degree 3 turns a frame by a quarter turn in the plane normal to the hinge. Whether a marked
  tiling can absorb a quarter turn locally depends on whether the rule has a symmetry there; the 72 assignments have
  only the transposition (0 1), and no marking has a three-fold symmetry.

## First computation

The smallest closed 4D complexes with hinges of degree 3 and 5: the boundary of the 5-cube (every hinge has degree 3) and
products of the 2D complexes already used in 3D. Subdivide, place bare chairs (D1 gives the block), and minimise the
number of contacts outside P\* over the frames, exactly for the smallest and by annealing for the next. Compare with the
same on the flat 4-torus, where zero must be reachable.

This needs D1 first: the state of a block, and the law on faces if there is one.

## Ends if

- zero defects are reachable on a complex with hinges of degree ≠ 4 (the rule does not see curvature), or
- the least defect count depends on the complex in a way that is not a sum of local terms, or
- it is local but a function of the register state alone, as in 3D (then this is D1's model and not an action for the
  geometry).

## Not read

Regge (1961). The tetrad formulations of gravity (Cartan; Palatini; Plebanski) and their lattice versions. Group field
theory and spin foams, where a group element sits on every face of a simplex. Named only; nothing was opened.
