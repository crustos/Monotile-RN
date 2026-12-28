# D5. The hierarchy as a bulk

## The idea

A hierarchical tiling is two things at once: a tiling of R^N, and a tree. Each tile lies in one supertile, each supertile
in one of the next level, 2^N children at each step. The certificate says the tree is unique and locally determined by
the tiling. The tree has one more direction than the tiling: the level.

Networks of this shape are where area laws and their corrections come from in other settings: the minimal cut through a
tree-like network that separates a region of the boundary from the rest counts the entanglement of states built on it.
`toymodel_v20` needed exactly this from its matter: an area law, and a first law that reaches into the depth.

**Hypothesis.** Put one unit of capacity on every parent–child link and on every contact between sibling tiles. The
minimal cut separating a ball of the tiling from its complement grows as the surface of the ball, with a correction
logarithmic in its radius, and the cut passes through the tree to a depth of the logarithm of the radius.

## What is exact already

- Chair centres of level n have one 2-adic valuation in all coordinates (`toymodel_v17` S1): the level of the least
  common supertile of two tiles is a 2-adic distance. The tree is a 2-adic object and the tiling is limit-periodic.
- Substitution counts are closed forms: 2^N children, notch vectors summing to 2^n (1, …, 1).
- The number of supertiles of level n that meet the surface of a region is a surface term by the same counting.

## Questions

1. The minimal cut for cubes and balls, exactly, by the substitution (a max-flow on a level-4 or level-5 patch first).
2. Does the marking matter? The bare hierarchy already has the tree. What the marking adds is that the tree can be read
   from the tiling locally, so a state on the tiling can be built from a state on the tree by local rules. Is there a
   natural state: one tensor per supertile with 2^N + 1 legs, the same at every level, fixed by the 192 rotations?
3. With such a state, the modular Hamiltonian of a half-space. Is it local with a weight growing away from the cut (the
   first-law form that `toymodel_v20` found for free fermions)?
4. The level as time or as radius. In the tree a step up doubles lengths. A uniform rate per level is a logarithmic time.

## First computation

Max-flow minimal cuts on the supertile tree plus contact graph of a level-4 patch in three dimensions (4096 tiles) for
cubes of side 2 to 16. One page of code with any max-flow routine.

## Ends if

- the minimal cut is proportional to the volume (the tree does not shield the interior), or
- it never enters the tree (the contact graph alone gives the minimal cut: then this is a lattice and the hierarchy adds
  nothing).

## Caution

The limit of this structure is 2-adic, not real: balls of 2-adic radius are supertiles, not round balls. Results about
minimal cuts of supertiles are trivial (one link). The content is in regions that are round in R^N and so cut across
the tree.

## Not read

Tensor networks with the geometry of a tree or of a hyperbolic tiling (MERA; the holographic codes on hyperbolic tilings),
and the 2-adic versions of the bulk–boundary correspondence on the Bruhat–Tits tree. Named only; none opened.
