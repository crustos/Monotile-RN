# model_v1

Scripts for the plan in [`PLAN.md`](PLAN.md). One section per stage. Labels as in `research/README.md`:
**Exact** (every case enumerated), **Numeric** (sampled), **Negative**, **Argument**, **Hypothesis**.

The N = 3 rule is the certified assignment of the paper. The N = 4 rule is class 0 of `n4/`, which is our computation
and **has not been reviewed by the author**. Every N = 4 line below carries that condition.

| file | stage | run | time |
|---|---|---|---|
| `m1_core.py` | S0 | `python3 research/model_v1/m1_core.py --tests` | 6 s |
| `m1_erase.py` | S1 | `python3 research/model_v1/m1_erase.py` (`--tests`: 2 s) | 6 min |
| `m1_price.py` | S2 | `python3 research/model_v1/m1_price.py` (`--tests`: 2 s; `--deep` adds N = 4 at level 4) | 25 s; 6 min |
| `m1_block.py` | S3 | `python3 research/model_v1/m1_block.py` (`--tests`: 5 s) | 25 s |
| `m1_chairs.py`, `c/chairmc.c` | S3b | `python3 research/model_v1/m1_chairs.py law`, `states`, `phases`, `change` (`--tests`; needs gcc, `law` needs python-sat) | 1 min; 1 s; 30 min; 6 min |
| `m1_time.py` | S3c | `python3 research/model_v1/m1_time.py exact`, `run` (`--tests`; needs gcc) | 1 min; 90 min |
| `m1_director.py`, `c/director.c` | S3d | `python3 research/model_v1/m1_director.py exact`, `scan`, `fit` (`--tests`; needs gcc, `exact` and `fit` need scipy) | 2 min; 2 h; 5 s |
| `m1_hinge.py`, `c/hinge.c` | S5a | `python3 research/model_v1/m1_hinge.py run`, `ordered` (`--tests`; needs gcc) | 2.5 h; 10 min |

`cache/` holds P\* for each rule after the first run and is not committed.

Words: a **tile** has cells and a frame; a **re-marking** keeps the cells and changes the frame (3 choices for N = 3, 12
for N = 4); a **contact** is a pair of tiles sharing part of a facet; it is **good** when its relative pose is in P\*;
**H** is the number of contacts that are not good. A level-n patch has 8^n or 16^n tiles.

## S0. The core

`m1_core.py` loads a rule, builds a patch with its contacts, and counts H. Its tests reproduce `first_facts.py`.
**Kill condition (numbers not reproduced): not met.**

- **Exact.** N = 3: 44 relative poses in P\*; 24 orientations; 3 markings of the block; level 3 has 512 tiles, H = 0, 225
  interior tiles, each with one admissible frame out of 3. `good()` agrees with `cert3.Rules.pair_ok` on every pair and
  every re-marking of a level-2 patch.
- **Exact.** N = 4, class 0: 228 relative poses; 192 orientations; level 3 has 4096 tiles, H = 0, 1362 interior tiles
  with 9, 10 or 16 neighbours, each with one admissible frame out of 12.
- **Exact.** P\* is closed under inversion (N = 3 and N = 4 class 0). A contact does not have a direction.
- **Exact.** P\* is mapped to itself by one permutation of a tile's own axes besides the identity: the transposition
  the assignment was built with. No 3-cycle does. (N = 3; N = 4 classes 0, 1, 5, 35.)

## S1. Erasure: the marks are fixed bits

Erase the frames of all tiles within r contacts of an interior tile; count the markings of the erased set with every
contact good, inside and to the outside. **Kill condition for "the rule is a code" (an erased set with more than one
marking): not met.**

| rule, patch | r | tiles erased | balls | markings | found by propagation alone |
|---|---|---|---|---|---|
| N = 3, level 4 | 1 | 8 to 9 | 200 | 1 each | all |
| | 2 | 30 to 41 | 200 | 1 each | all |
| | 3 | 80 to 97 | 200 | 1 each | all |
| | 4 | 174 to 192 | 26 (all there are) | 1 each | all |
| N = 4 class 0, level 3 | 1 | 10 to 17 | 173 (all there are) | 1 each | all |

- **Numeric.** Every erased ball has exactly one marking, and no search is needed: removing frames that have no good
  partner, repeatedly, leaves one frame per tile.
- **Numeric.** The outside alone does not do it. Checked only against the tiles outside the ball, a tile of the ball
  keeps on average 1.24, 1.57, 1.85, 2.07 of its 3 frames (r = 1 to 4), and 2.84 of 12 for N = 4. The tiles of the ball
  then fix each other. The determination goes from the surface inward.
- **Not done.** N = 4 with r = 2: level 3 has no tile that deep, and level 4 was not run for erasure.
- **Exact.** All interior frames erased, surface frames kept: one marking, by propagation alone (N = 3, levels 2, 3, 4:
  11, 225, 2765 interior tiles).
- **Exact.** All frames erased: a level-n patch has exactly 3 markings (N = 3, levels 2, 3, 4) and exactly 12 (N = 4
  class 0, levels 1, 2, 3). Give one tile any of its frames and every other frame follows by propagation alone.
- **Exact.** Those 3 and 12 markings are the patch turned by the rotations of its own cells (S2: all of them have H = 0
  and they are 3 and 12 different markings). A patch has no freedom except its position as a whole.

So answer one of Section 0 of the plan holds for re-markings: **the rule is a code and nothing is left to choose.**
This is a statement about frames with the cells kept. Refilling a region with tiles in other positions has not been
tried (plan, Section 8).

## S2. The price list

**Kill condition (one price per tile, additive, no structure): not met.** The prices depend on what is changed and
where, and they do not add. But the outcome the plan hoped for, a wall with a price per face, **is not there either**.

### One tile and two tiles

| rule, patch | interior tiles | price of a wrong frame (contacts gone bad): number of cases |
|---|---|---|
| N = 3, level 5 | 27045 | 2: 16374; 4: 37716 |
| N = 4 class 0, level 4 | 38738 | 1: 78702; 2: 60463; 3: 68720; 4: 112406; 5: 60782; 10: 12285; 12: 24570; 15: 8190 |

- **Exact.** No wrong frame is free. For N = 3 the two wrong frames of a tile cost the same: 2 for 8187 tiles and 4 for
  18858. For N = 4 the cheapest wrong frame of a tile costs 1 (30552 tiles), 2 (4091) or 10 (4095).
- **Numeric** (400 touching pairs each). No pair re-marked together is cheaper than the cheaper of its two tiles alone.
  Some are cheaper than the sum of the two (173 pairs for N = 3, 59 for N = 4).
- **Numeric** (touching interior pairs, every joint re-marking). The price of a joint re-marking is the sum of the two
  single prices for 1207 of 1981 pairs (N = 3, level 5) and for 270 of 691 (N = 4, level 4). The prices do not add.

### A supertile turned in place

**Correction to the plan.** S2(c) asked to re-mark a supertile "as another solution would mark it". Under one rule that
is not defined: the contacts inside such a supertile are not in this rule's P\*. What can be done is to turn a supertile
by a rotation of its own cells. Its cells are a chair of side 2^m, mapped to itself by every permutation of its axes;
the even ones are rotations (2 for N = 3 besides the identity, 11 for N = 4). Every cell is kept, the contacts inside
stay good (checked: 0 bad inside in every case), and the bad contacts are on the surface.

| rule | supertile | tiles | contacts across its surface | tiles whose frame changes | bad contacts |
|---|---|---|---|---|---|
| N = 3 | level 1 | 8 | 25 to 32 | 2 | 2 or 4 |
| | level 2 | 64 | 97 to 104 | 4 | 2 or 4 |
| | level 3 | 512 | 386 to 392 | 8 | 2 |
| N = 4 class 0 | level 1 | 16 | 65 to 80 | 10, 12 or 15 | 1 to 5, or 10, 12, 15 |
| | level 2 | 256 | 514 to 528 | 104 to 176 | 2, or 10, 12, 15 |

(30 supertiles of each size, or all there are: 11 at level 3, 26 at N = 4 level 2; every rotation of each.)

- **Negative.** The price of turning a supertile does not grow with its surface. From 8 to 512 tiles (N = 3) the surface
  goes from about 30 to about 390 contacts and the price stays 2 or 4. From 16 to 256 tiles (N = 4) the surface goes
  from about 70 to about 520 and the price stays 2, or 10, 12, 15 by the kind of rotation. There is no wall with a
  price per face. A turned region of any size measured is as cheap as one wrong tile.
- **Exact.** N = 3: turning a level-m supertile changes the frames of 2^m tiles only, those on its diagonal (the tiles
  that are child 0 or child 1 at every level). All other tiles land on a tile that already has that frame. The bad
  contacts are at the two ends of the diagonal.
- **Numeric.** N = 4: turning changes the frames of most of the tiles (104 to 176 of 256), and the price is still fixed.
  Where the bad contacts sit was not located.

### N = 3: the diagonal is a chain

Give each of the 2^m tiles on the diagonal of a level-m supertile its own state t in {0, 1, 2}: the frame it has when
the supertile is turned t times. Then

    H = (number of neighbours on the diagonal with different t) + a [t ≠ 0 at the first end] + b [t ≠ 0 at the last end]

with a = 1 and b = 1 or 3, by the supertile.

- **Exact.** Checked for every state of the chain: 9 states at level 1, 81 at level 2 (30 supertiles each), 6561 at
  level 3 (all 11 supertiles inside a level-5 patch). b = 3 for 18 of 30 supertiles at levels 1 and 2, and for none of
  the 11 at level 3.
- A single tile is the chain of length one: price 1 + b, which is the 2 or 4 of the table above.
- **Argument.** A turned stretch of the chain costs 2 whatever its length: one unit where it starts and one where it
  ends. The two ends can be moved apart along the diagonal at no cost. Inside one diagonal the violations are free
  points on a line, and the line is as long as the supertile is wide.
- **Numeric.** The chains are not the whole account. Of 1915 touching pairs on different diagonals, 708 do not have
  additive prices (and all 66 pairs on the same diagonal, as the formula says). What two chains do to each other was
  not measured.

## S3. The block and the law across its faces

The block is {0..3}^N minus its corner cells: 2^N chairs around the centre, one per orthant. Blocks sit on the lattice
4 Z^N and the corner cells stay open, as in the other repository.

### Two sets of relative poses

- **Exact.** Not every relative pose of P\* occurs between touching tiles inside a supertile.

| rule | P\* | kinds occurring inside a supertile of level 1, 2, 3, ... |
|---|---|---|
| N = 3 | 44 | 21, 30, 30, 30, 30 |
| N = 4 class 0 | 228 | 56, 86, 88, 88 |
| N = 4 class 1 | 217 | 56, 86, 88 |
| N = 4 class 5 | 234 | 56, 86, 88 |

So there are two counts on a marked patch: **H**, the contacts outside P\* (the rule is broken), and **D**, the contacts
inside P\* of a kind that no finite supertile contains. S1 and S2 are about H. The other repository's "contact outside
the hierarchy" is D: its 17 classes of 24 are, counted with both orders, these 30 of 44.

- **Hypothesis.** The kinds of P\* that do not occur are the contacts across the boundary between two supertiles of
  unbounded level. Not checked. For N = 4 they are 140 of 228, which is worth a question to the author.

### N = 3: the director law comes out of P\*

- **Exact.** Inside a block every contact allows 3 of the 9 pairs of frames, and all 3 occur. The block has 3 markings.
  Each is fixed by 8 rotations of the block, with quarter turns about one axis: its director. The three have the three
  axes.
- **Exact.** Across a face there are 4 facing pairs of chairs. **All 9 pairs of frames are in P\***: H = 0 for every
  pair of markings across every face. Under P\* the blocks do not see each other, and a lattice of n blocks has 3^n
  markings.
- **Exact.** 7 of the 9 occur. D = 4 (all four facing pairs) exactly when the two blocks have the same marking and its
  director is not the axis of the face, and D = 0 otherwise.

**The prediction of the plan holds, with one change: the law is a law for D, not for H.** The other repository found the
same with Chair44's own decoration (12 unit faces per face are these 4 contacts). Both of its facts, "any two blocks fit"
and "the defect count is a director coupling", follow from P\* and the list of occurring kinds, with no search.

### N = 4: the block is not a register in the sense of the plan

**Corrected by S3b below.** The count and the kill condition stand, but the conclusion first drawn here, that nothing
coarser than single frames is left, was wrong: 82.5% of the markings carry one of three block states.

**Kill condition met** (more markings than 12^8).

- **Exact.** Inside a block every contact allows 72 of the 144 pairs of frames (each frame has 6 partners), and all 72
  occur. A cycle of 4 chairs has 1512 markings, the 8 chairs on a 3-cube 340,632, and the block
  **15,610,118,760** (transfer matrix over the 4-cube graph as a 4 x 4 torus; checked against a direct count on 8
  chairs). 12^8 = 429,981,696. The number does not factor into small parts (2^3 · 3^2 · 5 · 17 · 79 · 83 · 389).
- **Exact.** The same numbers for classes 0, 1 and 5.
- **Exact.** Across a face there are 8 facing pairs of chairs. All 144 pairs of frames are in P\* (H = 0 always);
  78 of them occur and 66 do not.

So in four dimensions the frames of the 16 chairs around a point are not tied into a few states. What is left is a
model on chairs, not on blocks: each chair has 12 frames; its 4 contacts inside its block are a hard condition (72 of
144); its 4 contacts across faces are free under P\* and carry D (66 of 144). The same description fits N = 3 (3 hard
contacts with 3 of 9; 3 contacts across faces with 2 of 9 carrying D), where the hard conditions happen to leave 3 states.

- **Not done.** The form of the 12 x 12 table of D (it has 9 different rows, so it is not a function of one axis of each
  frame); the least D on a lattice of blocks; the orbits of the block's markings under its 192 rotations.

## S3b. The chair-level model in 4D

One site per chair on a periodic (2L)^4 lattice (L blocks a side), 12 frames per site. Links alternate: inside a block the
contact must be in P\*; across a face it costs D = 1 when its kind does not occur inside supertiles. The weight is
exp(−beta D). **None of the three kill conditions is met.**

### The law

- **Exact.** One law holds for every contact, direction and place, in terms of the two chairs' own axes. Inside a block it
  depends on the relative frame only (6 of 12 allowed), not on the direction of the contact. N = 4 classes 0, 1 and 5
  have the same law, so everything below holds for all three.
- **Exact.** States with D = 0 exist on the tori of L = 1, 2, 3 blocks (N = 4) and L = 2, 3 (N = 3) (SAT).

### Two kinds of block state

- **Pairing** (3 values): the pair of planes xy|zt, xz|yt or xt|yz that carries the chair's own axes 01|23.
- **Axis** (4 values): the world axis that carries the chair's own axis 2.

| allowed pairs of frames | inside a block | across a face |
|---|---|---|
| equal pairings / different | 16 of 16 / 4 of 16 | 12 of 16 / 7 of 16 |
| equal axes / different | 9 of 9 / 3 of 9 | 5 of 9, or 3 of 9 if the axis is the link's / 5 of 9 |
| pairing against axis | 6 of 12 | **12 of 12** if the link's direction and the axis are a pair of the pairing; else 4 or 6 |

- **Exact.** A block whose 16 chairs share a pairing satisfies every inside contact whatever else the frames do:
  3 · 4^16 = 12,884,901,888 markings, 82.5% of all. Blocks that share an axis: 4 · 3^16 = 172,186,884, 1.1%.
- So the 4D block does carry a small state, with free internal frames, where the 3D block carries the state and nothing else.
- **Exact.** Where all chairs have one pairing, a link along d costs 1 exactly when d lies in the {0,1} plane of both. Each
  chair is then one bit (which of the two planes), and the 16 chairs around a corner decouple from all others. The energy
  is that of a 4-cube of 16 bits, solved exactly.

### Phases (Numeric, L = 4 and 6 blocks, 4096 and 20736 chairs)

| beta | phase | order |
|---|---|---|
| below about 0.185 | disordered | none |
| about 0.185 to about 0.55 | **pairing** | one of the 3 pairings everywhere |
| above about 0.55 | **checkerboard** | blocks of one parity carry pairings, the others axes; which pairing and which axis varies from block to block |

- **First change.** At L = 6, ordered and disordered starts agree on both sides: pairing order 0.16 and 0.06 at 0.18, 0.61
  and 0.64 at 0.19. D per chair falls from 0.75 to 0.65 between them. No hysteresis was seen, so whether the change is a
  jump is **not decided** (a three-state order in four dimensions would be expected to jump).
- **The pairing phase** follows the exact 4-cube: D per chair 0.4410 against 0.4346 at beta = 0.5, 0.3461 against 0.3436 at
  1, 0.0629 against 0.0612 at 2. The peak of the specific heat near 1.7 is that of one 4-cube and not a transition.
- **Second change.** Starts that are half checkerboard and half pairing go to pairing in every run up to 0.5 (3 seeds at
  each beta, L = 4; one run each up to 0.4 at L = 6). From 0.55 on the outcome varies with the seed, and many runs were
  still mixed when they stopped. The value 0.55 is a bracket from 0.5 to 0.8, at L = 4 only.
- **It lasts.** Above beta of about 1.9 the pairing phase has the lower D. Integrating D from the change, ln Z per chair still
  favours the checkerboard at beta = 7, by 0.08 to 0.15 for a change anywhere from 0.5 to 0.8. It wins there by its number
  of states, not by its energy.
- **Limits.** The checkerboard needs an even number of blocks a side. At large beta moves between blocks are rare: several
  runs from a checkerboard start kept walls between its two sublattice choices (checker order near 0, for example L = 4 at
  beta = 1 and L = 6 at 0.75 and 3).

### Reading

- **Argument** (taken up in S3c, where it fails as a law). If one of the four axes is time, a pairing names one space axis, the one paired with time (xt|yz names
  x). The 4D pairing then gives each block the same three values as the 3D director. That says nothing yet about their
  laws: equal directors cost D in 3D, equal pairings lower it in 4D.
- **Not shown.** That either order carries a massless or long-range field. Both break a discrete symmetry, and such orders
  normally do not.

## S3c. One axis as time

### (a) The pairing is not a director. Kill condition met

- **Exact.** Even permutations of the world axes keep the 4D model. Four of them fix every pairing, and those four carry any
  axis to any other. So nothing written in pairings alone can tell one direction from another, time included.
- **Exact** (check). A wall between two different pairings around a corner has one cost for all 6 ordered pairs and all 4
  directions (0.869 at beta = 0.5, 1.345 at beta = 1, in units of ln Z per corner).
- The reading of S3b, "xt|yz names the space axis x", is a correct labelling and has no consequence for the law. The 3D
  director law depends on the direction of the face; the pairing law does not. The two registers have the same number of
  states per block and different laws. The axis blocks do see directions.

### (b) Reflection positivity

Reflecting time changes the parity, and so the chirality, of a site. The reflection therefore needs an odd map of a chair's own
axes that keeps the law. **Exact:** there is one, the transposition the rule was built with. The table gives the
eigenvalues of the kernel of one cut link.

| model | plane through the blocks | plane between blocks |
|---|---|---|
| N = 3 | 1, 1, 1: **positive** | negative ones for every beta > 0 tried |
| N = 4, all frames | −1 (six times), 2, 2, 2, 3, 3, 6: **not positive** | negative ones for every beta > 0 tried |
| N = 4, pairing model | 4, 4, 4, 0 (nine times): **positive** | not positive as a link; see the step below |

- **Exact.** The N = 4 model as a whole fails for both kinds of plane, with the only on-site map there is. **Kill condition met
  for the full 4D model.** Reflections combined with a permutation of space were not tried.
- The **pairing model** is the same model with every block in a pairing state (82.5% of the block's markings). It is a
  restriction made by hand. It passes for planes through the blocks.
- **Argument** (Osterwalder and Schrader, named from memory). Positivity for planes through the blocks gives the pairing
  model, and the 3D model, a Hilbert space and a self-adjoint step of time by one block. In 4D the state on a time slice is
  one of 3 values per block of space.

### (c) The step of time in the pairing model

- **Exact.** The step is a product of weights of corner 4-cubes. On spaces of 1, 2 and 4 blocks (3, 9, 81 states) it is
  symmetric. For beta up to 0.5 all its eigenvalues are positive on these spaces, so it is exp(−Hamiltonian) there. For beta of 1
  and more some are negative (20 of 81 at beta = 1, the least −0.8% of the largest). Two steps together are always positive.
- **Exact.** The three lowest levels close up as beta grows (splitting on 4 blocks: 1.17 at beta = 0.2, 0.125 at 0.5, 0.015
  at 1), while the next level stays away (1.9, 2.4, 3.4). That is the three pairings as three vacua.

### (d) The transition jumps (Numeric)

Pairing model, up to L = 10 blocks a side (160,000 chairs), ordered and disordered starts. Order is 0 for equal shares of the
three pairings and 1 for a single one. The histogram counts 400 configurations by order, in ten bins from 0 to 1.

| L | beta | start | histogram |
|---|---|---|---|
| 6 | 0.169 | disordered | 15 14 22 34 96 168 50 1 0 0 |
| 8 | 0.1685 | disordered | 64 24 6 24 148 133 1 0 0 0 |
| 10 | 0.168 | ordered | 125 13 3 49 198 12 0 0 0 0 |
| 10 | 0.168 | disordered | 389 11 0 0 0 0 0 0 0 0 |

- Two separate peaks appear and the gap between them empties as L grows. At L = 10 and beta = 0.168 the two starts disagree
  over the whole run. **The transition is a jump, at beta = 0.168 to 0.1685**; D per chair falls from about 0.77 to 0.72.
- So there is no point there where the correlation length diverges, and **no continuum limit** at this transition.
- The first change of the full model (S3b, beta about 0.185) breaks the same three-state symmetry. That it jumps too is likely
  and was not tested.

## S3d. The 3D model with one axis as time

One director per block; two neighbours along axis a cost J when they are equal and not a (J = 4 beta in units of D). With one
of the three axes as time this is a theory in **2 + 1** dimensions, not 3 + 1. The staggered order near J = 1.45 was known from
the other repository (toymodel_v16, S24), as was the anisotropy. Reference: the three-state Potts antiferromagnet, where every
equal pair costs J.

### (a) The step of time

- **Exact.** On spaces of 2x2, 2x3 and 2x4 blocks the step is symmetric. Its second eigenvalue is **negative** at every J tried:
  the leading state alternates from one step to the next. One step is therefore not exp(−Hamiltonian); two steps are.
- **Exact.** The gap over two steps shrinks as J and the space grow (second eigenvalue on 2x4: −0.21 at J = 0.5, −0.63 at
  1.45, −0.86 at 4).

### (b) The transition is continuous (Numeric, L = 8 to 48)

**Kill condition not met.** Curves for different L cross, the specific heat stays finite (0.34 to 0.51), and no second phase
appears. Finite-size fits to all three quantities (`results_director_fit.json`):

| | the law | O(2) |
|---|---|---|
| critical J | 1.444 ± 0.001 | |
| nu | 0.70 ± 0.02 | 0.6717 (arXiv:1912.03324 quotes 0.67169(7)) |
| eta | −0.01 ± 0.03 | 0.038 (from the same paper) |
| fourth-moment ratio U at the transition | 1.305 ± 0.01 | 1.236 at L = 32 and rising (reference model, our run) |
| correlation length over L at the transition | 0.48 to 0.52 | 0.58 (reference model, our run) |

- The errors cover the spread between fits; the fits without a correction term are poor for small L.
- **The class is not decided.** The exponents are within about two errors of O(2). U and the length ratio are not those of
  the reference, but both can shift when space is anisotropic, so they do not settle it.

### (c) The angle in the ordered phase is pinned, slowly

c6 = mean of cos 6θ, θ the angle of the staggered order: 0 when the angle is free, ±1 when it is pinned.

| J | L = 16 | L = 32 | L = 64 |
|---|---|---|---|
| 1.50 | 0.00 ± 0.01 | −0.03 ± 0.01 | −0.05 ± 0.04 |
| 1.55 | −0.03 ± 0.01 | −0.06 ± 0.02 | −0.24 ± 0.05 |
| 1.60 | −0.02 ± 0.01 | −0.11 ± 0.03 | −0.32 ± 0.06 |
| 1.70 | −0.05 ± 0.01 | −0.20 ± 0.02 | −0.73 ± 0.02 |
| 2.00 | −0.19 ± 0.01 | −0.61 ± 0.02 | −0.95 ± 0.00 |

- **Kill condition met** from J = 1.55 up, and not resolved at 1.50. The angle is free over short distances and pinned over
  long ones, over a length that grows towards the transition. The field of the ordered phase is light, not massless.
- At the transition c6 is 0 within errors at every L. The pinning has the opposite sign to the reference model's.

### (d) The tie between the director and the directions of space

Tie = correlation of the component along the wave vector's own axis over the one across it, at the smallest wave vector. It is
1 in the reference (1.00 to 1.01).

| L | 8 | 12 | 16 | 24 | 32 | 48 |
|---|---|---|---|---|---|---|
| tie at correlation length 0.475 L | 3.464(5) | 3.476(11) | 3.474(11) | 3.434(13) | 3.400(16) | 3.395(26) |

- **Numeric.** At the transition the tie falls by about 2% while L grows six times. It does not go to 1 on any size within
  reach.
- **Argument** (from the general theory, not checked against a table of the O(2) model). The term that ties the field to
  directions has two derivatives and two units of angle. At the O(2) point such an operator has dimension above 3, the
  bound for a spin-2 operator that is not a conserved current, and only slightly above it. So the tie would die out, but
  with a very small power of L. That fits the numbers. A separate critical point with a finite tie fits them as well.
- **What it means.** The stiffness of the field depends on the angle of the field itself: the director acts as a metric for its own
  waves. This is the closest thing to geometry found in model_v1. It is a property of one matter field on a fixed lattice,
  not gravity, and nothing here responds to a source.

## S5a. Hinges at the critical point of the 3D model

Known from the other repository (toymodel_v16, S6 to S9): the register lives on every closed orientable 3-manifold, the law has no
curvature term of its own, and the directors summed over induce a hinge term that depends on where the hinge lies and whose size
was not settled. New here: the critical point of S3d, larger lattices, and the ordered states.

**Setting.** n sheets of a torus joined crosswise along a slit of width r give two hinges of deficit −360 (n − 1) degrees at distance r,
here through the corners of the blocks. F(r) is their cost, −ln Z(r) + ln Z(0), per unit length; f(r) = F(r + 1) − F(r).
With time across the slit and n = 2, F is the Renyi-2 entropy of a strip of width r. The sampler is checked against a transfer
matrix on two sheets of 2x2x2.

### (a) A hinge has a finite cost. Kill condition not met

F levels off with r. For the pair, n = 2: 0.0148 ± 0.0002 at J = 1.0 (L = 16, r = 5) and 0.0978 ± 0.0006 at the critical J = 1.444
(L = 16, r = 8). In entropy terms this is an area law, with the hinge cost as its coefficient.

### (b) At the critical point the two hinges attract at long range. Kill condition not met

L² f at J = 1.444, box L x 2L x L:

| r / L (middle of the step) | L = 8 | L = 16 | L = 24 |
|---|---|---|---|
| 0.19 | 1.25 ± 0.01 | 1.42 ± 0.04 | 1.24 ± 0.11 |
| 0.31 | 0.59 ± 0.01 | 0.59 ± 0.04 | 0.66 ± 0.13 |
| 0.44 | 0.31 ± 0.01 | 0.35 ± 0.04 | 0.23 ± 0.11 |

- **Numeric.** The values agree across sizes to about 10%, so the force falls as 1/r² at fixed r/L, with no length in it. (At 0.19 the
  L = 16 value averages two steps of a steep curve.) F grows with r, so the hinges attract.
- **Numeric.** At J = 1.0 f is zero within errors from r = 2 on (L = 16; 0.00014 ± 0.00008 against 0.0072 ± 0.0002 at
  J = 1.444).
- **Argument.** Any critical field on such a space gives a force of this form (a Casimir force); only its size belongs to this
  model. It is not evidence for gravity. It is what a field with a continuum limit adds between hinges.

### (c) The cost is not linear in the deficit. Kill condition met

F for three sheets over two sheets (deficit −720 over −360), r = 4, L = 8: **1.605 ± 0.010** at J = 1.444 and 1.51 ± 0.03 at J = 1.0. A Regge
term, cost proportional to deficit, needs 2. So the induced term is not the Regge action at these large deficits. Whether it is linear for
small deficits cannot be asked on covers, whose smallest deficit is −360 degrees.

### (d) In the ordered phase the cost depends on how the director state lies to the hinge. Kill condition not met

Deep in the ordered phase the staggered order picks two of the three directors, one on even and one on odd blocks. The third is the
missing one. F(4) for a hinge pair along axis 2, slit across axis 1, L = 12, measurements sorted by the state both sheets are in:

| missing director | J = 3 | J = 5 |
|---|---|---|
| 1 (across the slit) | 0.027 ± 0.001 | 0.022 ± 0.001 |
| 0 (in the slit, across the hinge) | 0.028 ± 0.003 | 0.016 ± 0.002 |
| **2 (along the hinge)** | **0.058 ± 0.003** | **0.056 ± 0.003** |

- **Numeric.** A hinge along the missing director costs two to three times as much as one along either of the others. The first two rows
  should agree for a wide slit, since a quarter turn about the hinge exchanges them; they do, within 2 errors.
- **Argument.** The same numbers read the other way: with weights exp(−F · length), a hinge makes the state whose missing director lies
  along it less likely. So the director state steers hinges and hinges steer the director state. Neither the motion of a hinge nor the
  change of the state was simulated.
- **Limits.** One size, two values of J, deficits of −360 degrees only, hinges held fixed.

## What S1 to S5a say together

1. With the cells kept, the marking of a supertile has no freedom at all: one frame fixes a patch of any size.
2. A wrong marking of a region of any size measured costs a fixed, small number of contacts (H). In three dimensions that
   number is paid at the two ends of a line.
3. The register of the other repository is not made of violations. Its states all have H = 0. They exist because the
   corner cells are open, and their energy D counts contacts that the rule allows and no supertile contains.
4. In three dimensions that register is a director on each block, and its law follows from P\*.
5. In four dimensions a block state exists too, a pairing of the axes or a single axis, with free frames inside it. The
   model orders in two ways as beta grows.
6. The pairing does not see directions, so it is not the 3D director. Restricted to pairings the 4D model has an exact quantum
   step of time, but its transition jumps, so as it stands it gives no continuum field.
7. The 3D model does have a continuous transition, at J = 1.444, so it has a continuum limit there, in 2 + 1 dimensions. The
   tie between the director and space survives, nearly unchanged, on every size run.
8. Curvature and the director act on each other in the 3D model. A hinge has a finite cost; at the critical point hinges attract at
   long range; in the ordered phase the cost depends on the direction of the hinge against the director state. The cost is
   not proportional to the deficit, so this is not the Regge action.

**Hypothesis** (not tested): for N = 3 the chains of S2 and the director of S3 are the same degree of freedom seen under
H and under D.

## Not done

- S4 (orientations). S5a with hinges that move, with small or positive deficits, and with hinges at other places in the blocks.
- S3b: the order of the first change in the full model; the second change at L = 6; correlation lengths; the model on curved complexes;
  waves of the 3D model in time as
  against space; whether its critical point is O(2).
- N = 4: erasure at r = 2; where the bad contacts of a turned supertile sit; S1 and S2 for classes 1 and 5.
- Any change of cells.
