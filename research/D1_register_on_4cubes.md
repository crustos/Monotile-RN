# D1. A register on 4-cubes

## The idea

In three dimensions the tile gives a closed cube complex a register. Cut every cube into 4×4×4 cells, leave the corner
cells open, and the 56 cells of a cube are 8 chairs in one way; the marking can be put on them in exactly 3 ways (Exact,
`first_facts.py`, from the paper's P\* alone). So each cube carries a three-state variable, and contacts between cubes that
fall outside P\* are counted by a law on shared faces. That register, and the curvature of the complex seen through it, is
what the 2+1 and 3+1 work of `spectre-monotile-py` was built on.

The same construction in four dimensions needs three things, none of which is known.

## Questions, in order

1. **How many states has a 4-cube?** The block {0..3}^4 minus its 16 corner cells is 16 bare chairs in one way (Exact,
   `toymodel_v17` S5). Each chair can take 12 frames. How many of the 12^16 choices have every contact in P\*? For the
   first class the answer is not small: more than 3 000 000 partial fillings after 11 chairs.
2. **What is the state space?** In 3D it is one orbit of Z_3, a director. In 4D the candidates are a set with an action of
   the rotations of the 4-cube that fix the block (192). Its orbits, stabilisers and whether it factors over the 16 chairs.
3. **Is there a law on shared 3-faces?** Two blocks sharing a cubic face: which pairs of states have all their contacts in
   P\*? In 3D the answer is one sentence (equal directors not normal to the face are the only defect). A law of that kind
   is what makes an action.
4. **Does it depend on the class?** There are 36 classes and many more around them. If the count or the law differs from
   class to class, the choice of marking is a physical parameter. If it does not, it is a gauge (see D6).

## First computation

The count of question 1 by a transfer matrix over one axis of the 4-cube graph (each chair touches 4 others), or by a
contraction of the 16-site network with bond dimension 12. Hours of writing, minutes of running. Then the orbits.

## Ends if

- the count is 1 (no register: the marking is rigid on a block), or
- the count is astronomically large with no structure (the rule does not constrain a block; then the register is not a
  variable on cubes but on something smaller), or
- no law on shared faces can be stated without looking at whole blocks.

## What it would give

A statistical model on any closed 4D cube complex with exact weights, the 4D analogue of the director model. The sum over
complexes is then the engine of `toymodel_v16` with a matter sector it did not have to be given.

## Not read

Nothing external is needed for the first two questions.
