# model_v1

Scripts for the plan in [`PLAN.md`](PLAN.md). One section per stage. Labels as in `research/README.md`:
**Exact** (every case enumerated), **Numeric** (sampled), **Negative**, **Argument**, **Hypothesis**.

The N = 3 rule is the certified assignment of the paper. The N = 4 rule is class 0 of `n4/`, which is our computation
and **has not been reviewed by the author**. Every N = 4 line below carries that condition.

A paper is in [`paper/`](paper/): `chair_directors.tex`, by B. Hartshorn and J. Lockwood. It joins the results that work here with parts of `quantgrav_initial_state.tex` and
`quantgrav_lapse.tex` of spectre-monotile-py (with its results on graphs without lengths, toymodel_v21; `figures/graph_even.png` is its `even.png`); build with `python3 make_figures.py` and `latexmk -pdf chair_directors.tex`.
`paper/boundary_matching.py` computes one number that is in the paper only: on ten discs of Spectre tiles the free bits of the graph state equal the
largest number of touching pairs across the boundary that share no tile (Exact, those discs).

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
| `m1_cover.py`, `c/cover.c` | S5b | `python3 research/model_v1/m1_cover.py critical`, `directions` (`--tests`; needs gcc) | 80 min; 40 min |
| `m1_slices.py`, `c/graph.c` | S5c | `python3 research/model_v1/m1_slices.py holonomy`, `census`, `order` (`--tests`; needs gcc, `census` needs python-sat); `engine PATH` remakes `slices_engine.json.gz` from spectre-monotile-py | 1 min; 10 s; 17 min; 25 min |
| `m1_react.py`, `c/matter.inc` | S5d | `python3 research/model_v1/m1_react.py PATH scan`, `seeds`, `control`, `vertices` (`--tests`: 4 min); PATH is a clone of spectre-monotile-py; needs gcc | 45, 50, 20, 25 min |
| `m1_even.py`, `c/even.c` | S6 | `python3 research/model_v1/m1_even.py --run phases ordering sphere change crystal slow far` (`--tests`: 15 s; needs gcc) | 1 min for `sphere` to 20 min for `change` |
| `m1_hist.py`, `c/hist.c` | S7 | `python3 research/model_v1/m1_hist.py --run space` (`--tests`: 1 min; needs gcc) | 5 min |
| `m1_causal.py`, `c/causal.c` | S7b | `python3 research/model_v1/m1_causal.py --run grow growJ` (`--tests`: 1 min; needs gcc; stops and resumes) | 80 min; 16 min |
| `m1_first.py` | S8 | `python3 research/model_v1/m1_first.py --run long` (sets: ising, share, conv, long, jc, jc2, jc3; `--tests`: 1 min; stops and resumes) | 2.3 h; the others 1 h together |
| `m1_lapse.py` | S9 | `python3 research/model_v1/m1_lapse.py --run NAME` (sets: local, row, layers, fall, near, elastic, cut3; `--tests`: 2 min; resumes) | local 2 min; row 4 min; layers 7 min; fall 7 min; near 32 min; elastic 1 min; cut3 15 min |
| `m1_layers.py`, `c/layers.c` | S10 | `python3 research/model_v1/m1_layers.py --run NAME` (sets: free, uniform, long, ties, turn, block, blockf; `--tests`: 2 s; needs gcc; resumes) | 40 min together |
| `m1_towers.py`, `c/towers.c` | S11 | `python3 research/model_v1/m1_towers.py --run NAME` (sets: scan, closed, ties, free, turn, lapse, column, block, large; `--tests`: 20 s; needs gcc; resumes) | 2.5 h together; scan 4 min, turn 25 min, large 25 min |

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

## S5b. Hinges that move

**Setting.** All two-sheet covers of the torus, branched along lines between the blocks. A variable on every link says whether the link
changes sheet; a square with an odd number of changes is a unit of hinge (deficit −360 degrees). Hinges are closed lines and may bend,
meet, appear and vanish. The weight is exp(−J D − mu_a · length along axis a). At J = 0 this is Z2 gauge theory in three
dimensions. Checked against the sum over all 2^24 link settings at L = 2 (J = 0), and against S3d with hinges forbidden.

**None of the three kill conditions is met.**

### (a) Hinges avoid the axis of the missing director, weakly (Numeric)

Hinge units per square, J = 3, L = 8, averaged over the three ordered states:

| mu | along the missing director | along the other two | difference |
|---|---|---|---|
| 1.0 | 0.2463 | 0.2480 | −0.7% |
| 1.4 | 0.1007 | 0.1015 | −0.8% |
| 1.55 | 0.0171 | 0.0173 | −1.1% |

- The sign is the same in all three states, at every mu, at J = 5 and at L = 12. At mu = 1.0 and 1.4 the difference is many errors wide.
- The effect is far smaller than the factor of 2 to 3 found for a straight hinge pair in S5a. Moving hinges are short crumpled loops or
  a dense network, and each unit of length feels its neighbours more than the director.

### (b) Hinges act back on the director state (Numeric)

With hinges cheap or dear along axis 2 only, share of time in the state whose missing director is 2 (1/3 when the axes are equal), J = 3:

| mu along 0, 1, 2 | L = 8 | L = 12 |
|---|---|---|
| 1.6, 1.6, 1.2 (cheap along 2) | 0.292 ± 0.007 | **0.250 ± 0.020** |
| 1.2, 1.2, 1.6 (dear along 2) | 0.363 ± 0.007 | **0.497 ± 0.028** |

- Both move in the direction S5a implied, and the shift grows with the volume, as it must for an effect per unit of volume.
- **Caution.** In the control runs with equal mu the L = 8 shares scatter between 0.317 and 0.360, more than their errors allow. The L = 8
  errors are too small, and the result rests on L = 12.
- (a) and (b) are not independent: the change of the share with mu_2 is fixed by the difference of the densities in (a).

### (c) The critical point survives and moves (Numeric, L = 8 to 24)

| mu | squares with a hinge | critical J |
|---|---|---|
| no hinges (S3d) | 0 | 1.444 |
| 1.4 | 10% | about 1.375 |
| 0.6 | 35% | about 1.33 |

- At both mu the curves of the fourth-moment ratio for the four sizes cross, near the value 1.30 of S3d, and every histogram of the order has a
  single peak. So the transition is continuous with 10% and with 35% of the squares carrying curvature. Exponents were not fitted.
- **Moving hinges make the directors order more easily**: critical J falls as hinges are added.

### What this is and is not

- It is a model where matter and curvature both fluctuate, act on each other, and keep a continuum limit.
- **It is not gravity.** The curvature comes in one size, −360 degrees, and is a Z2 gauge field: away from its own transition its
  fluctuations are short-ranged. Nothing here plays the part of a gravitational wave or gives a long-range force from the
  geometry itself. The hinge density hardly responds to J.
- Positive curvature is absent, since covers have none.

## S5c. The director on the slices of the 3+1 engine

**The map is exact.** The space slices of the history engine (toymodel_v16, S12 to S41) are closed complexes of cubes, and S8 and S9 there show that
decorated tilings are one director per cube. Here the geometry is held fixed: slices are taken from the engine, directors are put
on them. `slices_engine.json.gz` holds 12 snapshots of three histories (T = 20, N4 = 4000 and 12000, delta = −1 and −1.5; slices of 314 to 1222
cubes are the largest of each). The N4 = 12000 run is short and its overall shape is not in equilibrium.

### (a) A rule for curvature and order. Exact; kill condition not met

Carry the ordered state of S3d (one director on even cubes, another on odd ones) around an edge where k cubes meet.

- **k even:** all six states return to themselves.
- **k odd** (deficit an odd multiple of 90 degrees): only the two states whose **missing director lies along the edge** return. The quarter turn left
  over exchanges two directors, the odd number of steps exchanges even and odd, and the two cancel only for that state.

**Numeric check.** Two spaces with all their odd edges along one circle, against flat space and the round box boundary, where they run in every
direction (J = 1.6 unless said; the critical J of flat space is 1.444):

| space | cubes | squared overlap of two copies | share of the director along the lines, J = 4 |
|---|---|---|---|
| flat torus | 512 | 0.0471 ± 0.0003 | 0.332 ± 0.002 |
| cube surface x circle (k = 3) | 2592 | 0.0412 ± 0.0002 | **0.246 ± 0.002** |
| L surface x circle (k = 3 and 5) | 2688 | 0.0419 ± 0.0004 | **0.251 ± 0.002** |
| boundary of the 4-box (k = 3, all directions) | 1000 | **0.0031** | 0.335 ± 0.001 |

This preference is the opposite of the one in S5a and S5b, where hinges of −360 degrees avoid the missing director. There the state is
allowed either way and only the cost differs; here the other states are forbidden.

### (b) The engine's slices are full of odd edges (Exact, 12 slices)

- **86% to 89% of all edges have odd k**, most of them k = 3.
- Every slice still has a state with D = 0 (SAT). So curvature does not force defects; it forbids the ordered pattern.

### (c) Directors do not order on the engine's slices. Kill condition met

n times the squared overlap of two independent copies: about 1 for no order, growing like n for any order, staggered or not.

| space | cubes | J = 1.6 | J = 2.5 | J = 4 |
|---|---|---|---|---|
| flat torus | 216, 512, 1728 | 12, 24, 68 | 33, 74, 234 | 40, 90, 288 |
| engine slices | 314, 404, 630, 1222 | 1.5, 1.4, 1.4, 1.4 | 2.2, 2.1, 2.1, 2.1 | 2.7, 2.7, 2.9, 2.8 |

- It does not grow with the slice at any J from 1 to 6. The specific heat has a rounded peak near J = 2.5 that does not grow either.
- **So the continuum limit of S3d does not carry over to the engine as it stands.** On these slices the directors are short-ranged matter.

### (d) Order comes back, in part, when curvature is thinned out (Numeric)

One slice of 314 cubes with every cube divided into m³:

| m | cubes | n x squared overlap at J = 2.5 | if every original cube ordered on its own |
|---|---|---|---|
| 1 | 314 | 2.2 | |
| 2 | 2512 | 3.7 | 1.1 |
| 3 | 8478 | 54 ± 8 | 3.7 |
| 4 | 20096 | 250 ± 33 | 8.7 |

- At m = 4 ordered regions reach over tens of the original cubes. Full order as in flat space would give about 2700.
- At J = 4 and 6 the values for divided slices fall again. Those runs start from random directors and are probably stuck, so they are not used.
- **Meaning.** The matter needs a scale of its own, finer than the scale at which the geometry fluctuates. That is an extra assumption, not
  something the model gives.

## S5d. Directors that act on the engine's geometry

**Setting.** The history engine of toymodel_v16 (thin steps, delta = −1, k2s = 1, k2t = 0.5, T = 10 slices, N4 = 2000; slices of about 165 cubes)
with c copies of the director field on every slice. The slices are not coupled in time. A move that replaces some cubes sums over all directors
of the new ones, so the joint weight of geometry and matter is sampled exactly. Each cube's sum is divided by 3: without that, matter
at J = 0 would push on the volume.

**Checks.** J = 0 leaves the geometry alone (77.36 ± 0.03 cubes against 77.43 ± 0.03 without matter), and summing over the new directors agrees with
drawing them blindly at three couplings, on a small history that mixes. At other couplings small histories stick in one state and
cannot be compared, and one of 14 comparison runs fell into the minimal state and stayed there.

### (a) One copy does not smooth space. Kill condition met

Share of edges with an odd number of cubes; the condition asked for a drop of at least 0.05.

| copies | J | runs | share of odd edges |
|---|---|---|---|
| 0 | | 5 | 0.827 ± 0.002 |
| 1 | 1.0 | 1 | 0.827 |
| 1 | 2.5 | 5 | 0.824 ± 0.003 |
| 1 | 5.0 | 1 | 0.821 |

(S5c found 0.86 to 0.89 on the largest slices of bigger histories; these slices are smaller.)

### (b) Nor do eight, within reach of the runs

| copies | J | runs | share of odd edges |
|---|---|---|---|
| 2 | 1.0, 2.5, 5.0 | 1 each | 0.817, 0.807, 0.800 |
| 4 | 1.0, 2.5, 5.0 | 1 each | 0.823, 0.806, 0.818 |
| 8 | 2.5 | 5 | 0.814 ± 0.006 |
| 8 | 1.0, 5.0 | 1 each | 0.849, 0.834 |

- Eight copies lower the share by 0.013 ± 0.006, a hint and not a finding.
- **Caution.** Runs with eight copies differ among themselves by up to 0.03 while each is steady, so their geometry is not in equilibrium: matter
  makes moves rarer (shifts are accepted 40 times less often than without matter). Single runs in the table scatter by at least 0.01.

### (c) No order

n times the squared overlap of two copies is 1.1 at J = 1, 2.1 to 2.3 at 2.5 and 2.7 to 3.0 at 5, for every number of copies, and the same on
the smaller and the larger half of the slices. These are the values S5c found on fixed slices. The round box boundary of 216 cubes has 5.5 at J = 2.5.

### (d) The control does not order either

With a term put in by hand that favours four cubes at an edge (strength g; two copies, J = 2.5):

| g | 0 | 0.05 | 0.1 | 0.2 | 0.4 | 0.8 |
|---|---|---|---|---|---|---|
| share odd | 0.807 | 0.793 | 0.755 | 0.752 | 0.730 | 0.799 |

- The best share is 0.73, with no order. At g = 0.8 the runs are stuck.
- The mean number of cubes at an edge stays between 3.57 and 3.61 throughout. It is fixed by the number of vertices per cube, and flat space needs 4.
  Asking for fewer vertices (k2t = −1) gives 3.61 and a share of 0.84; at k2t = −3 the engine accepts almost no moves and those runs are not used.
- So the second kill condition, which compares with the share at which the control orders, **cannot be judged as written: the control never
  ordered.** What can be said: in this engine neither the directors nor a direct smoothing term reaches a geometry on which directors order.

### What this closes

The hope that matter smooths space by itself, so that S3d's continuum limit appears in the engine, is **closed for one copy** and has no
support for up to eight. The obstacle is not the strength of the matter alone: the engine's geometries are far from flat at the scale of a
cube, and nothing tried here moves them.

## S6. Directors on spaces with only even edges

`m1_even.py`, `c/even.c`; `results_even.json`; figure `paper/figures/even.pdf`. Written after S5c had found that odd edges forbid the ordered
states. **Kill condition: met as to its purpose** (order needs a space that is not three-dimensional, or one that hardly fluctuates), and the
success line was met to the letter by a case that should not count; both below.

- **Exact.** A closed space of cubes with only even edges, in which loops shrink, is six perfect matchings between n/2 white and n/2 black cubes, one for
  each side of a cube. Every edge is a cycle that alternates between two of them, so evenness is automatic. (Coloured graphs, as in tensor models.)
- **Exact.** Cutting along two faces that together are a disc, and re-joining, keeps n and the topology. *Tests:* all 56 reachable spaces of 4 cubes with
  their directors (81 states each) and all 23772 of 6 cubes, against the weights: largest deviation of a class of equal weight 1.4 standard errors.
  After long runs every vertex link is a sphere, V - E + F - n = 0, and the first Betti number over two elements is 0 (three-sphere) or 3 (three-torus). Not proved: that the moves
  reach every space of the topology.
- **Numeric. Three kinds of space** (three-torus, lambda V - gamma sum (k/2-2)^2):

| kind | at (lambda, gamma) | vertices per cube, n = 4096 | edges with k != 4 | mean distance, n = 216, 512, 1728, 4096 | dimension |
|---|---|---|---|---|---|
| crumpled | (0, 0.1) | 0.109 | 0.785 | 4.03, 4.81, 6.00, 6.87 | grows: 4.9, 5.5, 6.3 |
| tree-like | (1.2, 0.1) | 1.809 | 0.766 | 14.0, 22.3, 43.2, 67.7 | 1.85, 1.84, 1.92 |
| flat | (1, 0.7) | 0.9999 | 0.0001 | 4.5, 6, 9, 12 | 3 |

- **Numeric. The directors order.** n <m^2> at J = 2.5 (four runs; the staggered order of the whole space; 1 means none):

| n | 216 | 512 | 1728 | 4096 |
|---|---|---|---|---|
| crumpled | 66.5(3) | 155.3(3) | 514.5(8) | 1218(3) |
| flat | 84.0(3) | 194.6(5) | 635.7(8) | 1492(2) |
| tree-like | 4.5(2) | 4.4(1) | 4.4(1) | 4.2(1) |

  In the crumpled spaces four edges in five are hinges, and <m^2> is still 79 to 82 per cent of its value on the flat space at the same J. On the odd slices of S5c nothing ordered
  at any J. So parity was the obstacle there, and not the amount of curvature. Trees do not order, as a branching chain cannot.
- **Numeric.** On the crumpled spaces (gamma = 0.1, lambda = 0) order sets in between J = 1.5 and 1.6 (moment ratio 1.47, 1.42, 1.54 at 1.5 and 1.305, 1.300, 1.226 at
  1.6 for n = 216, 512, 1728), near the flat 1.444. Two starts of a three-sphere of 512 cubes agree (n <m^2> = 181.8(1.3), 184.3(3) at J = 4).
- **Numeric. The change between crumpled and tree-like is a jump**, with no third kind in between (gamma = 0.1, n = 1728, a flat and a melted start agree at every point):
  vertices per cube 0.64, 0.85, 1.69 at lambda = 1.0, 1.05, 1.1. Dynamical triangulations have the same two phases and the same jump.
- **Numeric. The directors act strongly on the space.** With J = 2 the jump lies between lambda = 0.95 and 1.0 and not between 1.05 and 1.1. At lambda = 1.0 the space of 1728 cubes
  has 0.641(5) vertices per cube without directors and 1.689(0) with them. Where S5d found no effect of note on odd edges, here the matter chooses the phase, and it chooses the
  one in which it cannot order.
- **Not settled.** At gamma = 0.4 the flat and the melted start still differ after 16000 sweeps at n = 1728 (`slow`), so nothing is claimed there. For gamma of 0.7 and more they never meet
  (`far`, n = 216 and 512): which of the two is the stable one is not known. At gamma = 0.5 and 0.55 the flat space melts, slowly (`crystal`).

**The verdict, and a criterion that was too weak.** The flat space at (1, 0.7) meets the success line as written: its hinge density, 0.6 to 1.1 in ten thousand, does not fall with n, its distances grow as
n^(1/3), and the order grows in proportion to n. But its hinges are single small defects that come and go; at long distance it is a lattice. That is the model of S3d again and not a
fluctuating space. A better line would have asked for a fluctuation of the space at long distance. What S6 shows: evenness is what the directors need, and enough where space is well enough connected.
What it does not give is a three-dimensional space that fluctuates; that is missing from the geometry, with or without directors.

## S7. Histories of even spaces, and S7b: histories whose shape is free

`m1_hist.py`, `m1_causal.py`; `results_hist.json`, `results_causal.json`. The directors on cubes with one direction as time are a theory in 2+1 dimensions, so the histories are three-dimensional even spaces with a time on
them. Every cube stands on a corner; one bit for each cube and axis says which side is later. **Causal rule:** around every vertex the edges going up and the edges going down are divided by one closed curve, except at one first and one last vertex.

- **Exact.** On a three-sphere the rule at each vertex gives a time to every vertex, with no critical point but the two ends, so each level between them is one two-sphere.
- **Exact. The fold.** An even three-sphere with such a time maps to the flat cubic lattice, cube to cell, neighbours to the same or adjacent cells, and time is x + y + z. *Proof.* Cross a side of axis a: go to the next cell if it is later for one cube and
  earlier for the other, else stay. Around an edge with sides from axes a and b, the place of a cube relative to the edge is given by its own two bits, so the steps cancel. Every loop is made of such turns. *Tested* on the spaces of the runs.
- **Exact.** Of the disc moves of S6 at fixed n the rule leaves only those that share two adjacent edges, and these keep every cube over its cell. *Tested* by trying all disc moves of an independent program on all 524 histories reached from a box of 18 cells.
- **Numeric, and not counted.** From two copies of an L x L x L box (L = 4 to 16) the dimension is 2.7 to 2.9 with 17 to 39 in 100 edges hinges, and a flat and a mixed start agree. This met the success line as first written. It is
  a consequence of the fold: distances cannot be shorter than in the box one starts from.
- *Corrected in PLAN:* that the area of space does not change in time. The moves do not change it; along a history it does change.

**S7b.** Twin cubes put in or taken out along a bent disc of 2 to 4 faces change the shape. T and V - n stay (Exact, by the rule and by count), so Regge's action has no free coupling at fixed n.

- **Exact, tested.** All histories of up to 6 cubes with the ends of a box of one cell (1, 9 and 60 of 2, 4 and 6 cubes) and of two cells (1 and 18), listed by brute force: the moves reach all of them and no others, and the weights agree.
  (A first version of the program chose the number of moves in a sweep by the current n, which spoiled the balance between sizes; this test found it.)
- **Numeric. A universe forms by itself.** With T = 24 and about 1000 cubes the volume leaves the two ends, which become a stalk a few cubes thick, and gathers in one bulk. Nothing in the weight asks for this.
- **Numeric. How it grows** (`grow`: T = 12, 15, 18, 24 with n = 512, 1000, 1728, 4096, so T grows as n^(1/3); four runs each, two from the box and two from a compact start mixed at gamma = 0):

| growth with n | gamma = 0.1 | gamma = 0.2 | three-dimensional |
|---|---|---|---|
| length of the bulk in time | n^0.24(3) | n^0.30(3) | n^0.33 |
| largest slice | n^0.76(3) | n^0.72(4) | n^0.67 |
| mean distance | n^0.205(4) | n^0.228(8) | n^0.33 |

  In time the universe grows nearly as a three-dimensional one. In space it does not: distances grow too slowly, a dimension of 4.9 and 4.4. Between the last two sizes the exponent of the distance is 0.215 and 0.244, a little larger than over the whole range. 75 and 70 in 100 edges are hinges.
  At one fixed time, T = 24, with 1024 to 4096 cubes, the length grows as n^0.12(5) at gamma = 0.1, so part of the growth in the table follows the time that is given. At gamma = 0.2 it does not grow there, n^-0.02(10), but the two starts differ there by up to a factor of 1.6 at n = 1024, and the runs are too short.
- **Numeric. Directors on it** (`growJ`, two runs each). n <m^2> grows as n^0.28(11) at J = 5, gamma = 0.1, and as n^0.82(15) at J = 5, gamma = 0.2 (33, 69, 73, 205); order means n^1. At J = 3: n^0.28(8) and n^0.48(7). So no order is shown, and at gamma = 0.2, J = 5 it is not excluded.
  With directors the bulk is longer, and its length grows as n^0.32 to n^0.37 (each to 0.04).
- *Not used.* `scale` and `order` (one time T = 24, short runs: at n0 = 256 they fell into the bare stalk of 44 cubes, at gamma of 0.5 and more the box had not melted). `short` (T = 12 at every n): there the bulk fills all the time there is and can only grow sideways; it gave a length that does not grow, which was first taken for the answer.

**Verdict: the kill condition of S7b is met** by its first form: at gamma = 0.1 and 0.2 distances grow slower than n^(1/3.5) = n^0.286. The condition names every gamma up to 0.2; gamma = 0 was run only at T = 12, where distances grow as n^0.19, and gamma = 0.05 not at all.
What fails is space and not time. *Argument, why:* in causal triangulations the free coupling of Regge's action picks the phase. Here V is tied to n, and all edges are alike, so that coupling does not exist, and only gamma is left to make space smooth. Larger gamma would do so, but there this
program does not reach equilibrium.

## S8. The first law for the directors

Question: when a little energy is mixed into critical directors, does the entropy of a region follow, at every distance from the cut? Done on a strip (W cubes wide, one axis as time), which is a quantum chain and is solved with matrix product states. Results in `results_first.json`.

- **Numeric, where a strip is critical.** W = 1: a gap at every J up to 10 (rings up to L = 10: gap times length keeps growing). W = 2, open sides: critical at J = 2.547, class of the Ising model. Ratio of correlations at N/2 and N/4: 0.6339 at J = 2.55, N = 64, against 0.6338 in the exact critical Ising chain. The entropy of half the chain grows by 0.089 bits
  from N = 64 to 128 there; Ising: 0.083.
- **Numeric, the shares** (packet T^tau O |0>, tau = x/2, mixed in with weight eps; share of 2 pi x distance x energy, no fitted number):

| | x = 4.5 | 8.5 | 16.5 | 32.5 |
|---|---|---|---|---|
| directors, critical, eps = 1e-4 | 0.996 | 0.988 | 0.979 | 0.945 |
| directors, critical, eps = 1e-6 | 1.111 | 1.074 | 1.033 | 0.998 |
| Ising, critical, eps = 1e-6 | 0.987 | 1.001 | 1.002 | 0.973 |
| directors, J = 2 (gap), eps = 1e-6 | 1.126 | 0.962 | 0.663 | 0.373 |

- **Kill condition not met.** Share at x = 32.5 over that at x = 8.5: 0.93 (line: 0.9). The control fails as it must.
- **The success line is not met as it was written** (all shares within 0.05): the spread is 0.11, from the excess above 1 near the cut. Energy times distance varies by 9% about its middle (line: 10%).
  The excess over Ising fades with distance: 1.13, 1.07, 1.03, 1.03. *Argument:* it comes from high-energy parts of narrow packets, for which a turn around the cut on a square lattice costs more than 2 pi.
- *Changed after seeing the Ising reference, before seeing the critical strip:* N = 256 in place of 128, since at N = 128 the free end would have made the Ising chain itself fail. With N = 128 the directors' ratio is 0.81 and that of Ising 0.85.
- *Accuracy.* The result at eps = 1e-6 needs a large bond: at N = 256 the ratio is 0.91, 0.92, 0.93 for bond sizes 48, 64, 96.
- *Limit.* A strip is not the plane, and J = 2.547 is not J_c = 1.444. For the plane there is only the argument from scale.

## S9. A lapse on the directors

Question: does the matter of the chair give a lapse a mass, and does it fall as it weighs? Strip W = 2 of S8. Results in `results_lapse.json`. That a uniform lapse changes nothing is trivial for a sum of local energies; the directors have only a finite step T, so the following had to be measured.

- **Numeric, a local energy.** H = -1/2 ln T^2 in pieces over l columns; spread of each piece in the ground state:

| l | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| strip, J = 2.547 (critical) | 0.879 | 1.138 | 0.366 | 0.185 | | | | |
| one row, J = 2.547 | 0.698 | 0.967 | 0.323 | 0.166 | 0.081 | 0.038 | 0.018 | 0.009 |
| Ising, critical | 0.364 | 0.397 | 0.018 | 0.0013 | 1.6e-4 | 2.5e-5 | 4e-6 | 1e-6 |

  **The line set before the run was missed, by 1%:** a factor of 2 from l = 3 to 4 was asked, and it is 1.98. I went on, because the row shows that this is a steady decay (2.0 to 2.1 for each column up to l = 8) and no stall, and because the next test needs no logarithm. Whoever holds to the line as written should count S9 as stopped here.
- **Numeric, no mass.** Extra layers of cubes over l columns (a local rate of events): second-order cost G = 0.353, 0.342, 0.339, 0.339, 0.339 at l = 4, 8, 16, 24, 32. Only the agreement scaled: 0.081, 0.187, 0.399, 0.611, 0.823. Slope from 16 to 32: 0.08% of the contrast (line: 1%). **Kill condition not met.**
- **Numeric, fall** (eps(0) eps''(0); 1 expected near a critical point of speed 1):

| J | 1.5 | 1.75 | 2 | 2.25 |
|---|---|---|---|---|
| lightest: energy at rest | 0.430 | 0.290 | 0.177 | 0.087 |
| lightest: fall | 0.57(1) | 0.68(1) | 0.82(1) | 0.95(3) |
| next: energy at rest | 0.860 | 0.796 | 0.769 | 0.769 |
| next: fall | 0.751 | 0.79 | 0.81(1) | 0.83(1) |

  The two differ by more than 15% at J = 1.5, and both come nearer to 1 toward the critical point, so the kill condition (both parts) is not met. The plan named a third excitation; it was not separated. The energy of the lightest one bends strongly: at wave numbers of 0.2 to 0.4 it is well below the relativistic form. Errors: spread over the momentum window (0.08 to 0.12) and time.
- **Numeric, the matter's own elastic answer, Ising only.** Critical chain, H cut at three columns: E[N] agrees with the conformal anomaly, -(c v / 24 pi) int N'^2 / N, c = 1/2, v = 1.01 measured apart, to 1% for q < 0.4 and 2.4% at q = 0.8. With a gap (K = 0.40) R/q^2 falls: -0.0004 at q = 0.1 against -0.0126. So the sentence "begins at q^4" in the paper holds only with a gap; corrected there.
- **Not decided: the same for the directors.** H cut at three columns was tried (`cut3`, `cut3b`, `cut3c`). Its critical coupling is near 2.4. Its energy still falls by 0.012 from bond size 32 to 48, as much as the whole signal, and near the critical point two starts end in different states. The runs for R(q) were stopped.
- *Limits.* One strip, its own critical point. The elastic energy of the lapse is still put in by hand.

## S10. A lapse that fluctuates

Question: if the number of layers over each column is summed over, does the lapse get a law with nothing put in by hand? Columns of rods (strip W = 2), each a ring in time with n_x layers, layers in pairs; neighbours joined by every matching that keeps the order in time; unmatched rods have a free side; matching weight f (f = 1: no number by hand but the total volume). Results in `results_layers.json`.

- **Correction to what was said after S9.** The ends of a layer do not cost anything for the directors, they *gain*: ln<X> = 1.980 l + 0.382 for two layers (Ising: 1.859 l - 0.534). The 0.34 of S9 is the second-order part. With rigid layers the strip would tear.
- **Exact, counting.** Without matter the number of matchings of n with m layers falls off as exp(-(3/16)(n - m)^2 / n): stiffness kappa = 3/8. Proof in the paper; `test_counting`. Run: 0.380(3).
- **Numeric, stiffness with directors, f = 1** (weighted over the four longest waves):

| | N = n0 = 16 | 32 | 64 | n0 = 4 N |
|---|---|---|---|---|
| J = 1 | 0.314(1) | 0.312(4) | 0.310(8) | 0.315(4) |
| J = 3 | 0.276(4) | 0.277(3) | 0.275(7) | 0.282(2) |
| J = 10 | 0.268(7) | 0.274(6) | 0.283(8) | 0.288(4) |

  **Kill conditions 1 to 3 (tearing, mass, too soft) not met.** At N = n0 the longest wave alone is softer for J of 3 and more (0.18 to 0.23 for N up to 32); with n0 = 4 N it is not (0.27 to 0.30). There the fluctuation of n is half of n and the first-order formula does not hold.
- **Numeric, energy sets the lapse.** Eight columns of 32 get J + dJ; extra energy for each layer v dJ, v the violated bonds of a uniform run. Mean of the changes for +dJ and -dJ in the middle of the block, measured and predicted to first order: -0.241(9) and -0.271 (J = 1); -0.273(7) and -0.293 (J = 3); -0.317(21) and -0.304 (J = 3, f = 8). **Kill condition 4 not met** (line: 20%).
  Each sign alone against the full minimum of the action: within 3 to 18% at f = 1; 21 and 24% at f = 8, where the columns are shorter (64 layers).
- **Negative, no critical matter at f = 1.** m^2 V = 51, 56, 56 at J = 10 for N = 16, 32, 64: no order, at any J up to 10. **Kill condition 5 is met:** the lapse has a law, but the directors have lost their critical point.
- **Numeric, stronger ties by hand.** The fourth-moment ratio crosses between f = 10 and 14 for J = 10 and between 32 and 40 for J = 3 (N = 16 and 32, two runs each, not precise). Stiffness there: 1.49(2) at f = 12, 3.5(1) and 4.4(2) at f = 32 and 40.

**Verdict.** The law of the lapse comes out of counting, its constant g = 1/kappa too, and the matter's energy is its source. But matter and lapse are critical together only with one number f put in by hand. *Limits:* a strip; a sum with positive weights, not a real-time evolution; the vacuum energy is subtracted by fixing the volume.

## S11. Towers over a plane

Question: with four neighbours for each tower instead of two, do the directors stay critical at the natural weight f = 1, where the lapse gets its law from counting? Towers of single cubes on an L x L torus, each a ring in time; otherwise as S10. Results in `results_towers.json`.

- **Negative, f = 1.** No order for J = 1 to 10. M^2 / V at J = 10: 8.9, 10.6, 11.1 for L = n0 = 8, 12, 16. **Kill condition 1 is met.** This is a sum over graphs: of the walks around a vertical edge with all four matches, 0.26, 0.17, 0.13 close.
- **Negative, walks must close** (rule added after the first result, before its run; no number in it). Less order: 5.5, 6.1, 6.9. At f of 6 to 8 the towers also freeze into the flat lattice. **Kill condition met too.**
- **Numeric, ties by hand.** The fourth-moment ratio crosses at f = 1.7(1) for J = 10 and 2.7(1) for J = 3, L = 8 to 24 (one run each at L = 24). The strip needs 12 and 35. Energy: one peak. The order has the directors along x and y; the missing one is time, so two states, and the ratio at the crossing is near 1.6, the value of the three-dimensional Ising model (from memory). The class is not settled.
- **Numeric, stiffness.** kappa(q) = kappa + 1 / (2 n0 h), h = sum (2 - 2 cos q). The second term was found as a deviation (L = n0 = 8, 12, 16 without matter: 0.43, 0.58, 0.64 at the longest wave against 3/8), then explained, and its fall as 1 / n0 predicted and written into PLAN.md before the test: L = 8, n0 = 32 and 64 give 0.42 and 0.39.

| | no matter, long columns | J = 1, f = 1 | J = 10, f = 1 | J = 10, f = 1.8 | J = 3, f = 2.8 and 2.9 |
|---|---|---|---|---|---|
| kappa | 0.376(4) | 0.360(4) | 0.337(7) | 0.46(1) | 0.62(2) |

  *Kill condition 2* (read with the slip in PLAN.md corrected): not met for long columns.
- **Numeric, energy sets the lapse.** 4 x 4 of 12 x 12 towers with J + dJ, n0 = 48. Middle of the block, mean of + and -: -0.1145(37), predicted -0.1098 (J = 1); -0.061(4), predicted -0.055 (J = 3, f = 2.8). No fit. **Kill condition 3 not met.** Each sign alone differs by up to half at J = 3 (second order is left out).

**Verdict.** The law of the lapse carries over to the plane. The matter still needs one number by hand to be critical there, now 1.7 instead of 12. *Limits:* graphs, not spaces of cubes; L up to 24; fixed volume.

## What S1 to S11 say together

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
9. With hinges free to move, both directions of that action are seen directly, weakly, and the critical point of the directors
   survives. The curvature itself carries no long-range field.
10. Curvature of odd multiples of 90 degrees allows an ordered state only if its missing director lies along the hinge. The 3+1
    engine's slices have such hinges on almost nine edges in ten, and there the directors do not order. The two halves of the programme,
    a geometry that fluctuates freely and matter with a continuum limit, do not yet fit together at one scale.
11. Letting the directors act on the engine's geometry does not change this. One copy moves the share of odd edges by less than 0.01, and
    a smoothing term put in by hand does not reach an ordering geometry either.
12. On fluctuating spaces with only even edges the directors do order, also where four edges in five are curved. Parity was the obstacle. What is missing
    is a sum over such spaces that is three-dimensional at long distance; the plain sum gives crumpled or tree-like spaces, as for triangulations.
13. A time can be put on even spaces of cubes, and then they fold onto the flat lattice. The sum over such histories makes a universe with a stalk by itself. Given time in proportion, it grows in time nearly as a three-dimensional one should,
    but its space is too rough: distances grow too slowly. Whether the directors order on it is open.
14. On a strip, at its own critical point, the entropy of a region of directors follows the first law at every distance reached (to 32 columns), as in the Ising chain. With a gap it does not.
15. On the same strip the directors give a lapse no mass: extra layers of cubes cost only at their two ends. Their lightest excitation falls as it weighs when the critical point is near.
16. The law of the lapse, on a strip: summing over the number of layers gives a stiffness (3/8 from counting alone, 0.28 to 0.32 with directors), no mass, and fewer layers where the directors have more energy. At the natural weight the directors are no longer critical; they are again if the ties between columns are made 12 to 35 times stronger by hand.
17. The same over a plane: stiffness from counting, energy sets the lapse, and the directors are critical with ties 1.7 times (J = 10) to 2.7 times (J = 3) the natural ones, not 12 to 35 times. At the natural weight they still are not.

**Hypothesis** (not tested): for N = 3 the chains of S2 and the director of S3 are the same degree of freedom seen under
H and under D.

## Not done

- S4 (orientations). S5 with small or positive deficits, and with hinges at other places in the blocks.
- S3b: the order of the first change in the full model; the second change at L = 6; correlation lengths; the model on curved complexes;
  waves of the 3D model in time as
  against space; whether its critical point is O(2).
- N = 4: erasure at r = 2; where the bad contacts of a turned supertile sit; S1 and S2 for classes 1 and 5.
- Any change of cells.
