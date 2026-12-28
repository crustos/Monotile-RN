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

### N = 4: the block is not a register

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

## What S1 to S3 say together

1. With the cells kept, the marking of a supertile has no freedom at all: one frame fixes a patch of any size.
2. A wrong marking of a region of any size measured costs a fixed, small number of contacts (H). In three dimensions that
   number is paid at the two ends of a line.
3. The register of the other repository is not made of violations. Its states all have H = 0. They exist because the
   corner cells are open, and their energy D counts contacts that the rule allows and no supertile contains.
4. In three dimensions that register is a director on each block, and its law follows from P\*. In four dimensions the
   block has about 1.6 · 10^10 states and the variable is the frame of each chair.

**Hypothesis** (not tested): for N = 3 the chains of S2 and the director of S3 are the same degree of freedom seen under
H and under D.

## Not done

- S4 (orientations), S5 (curvature). S5 was to run only on a law from S3: there is one for N = 3 and none on blocks
  for N = 4.
- N = 4: erasure at r = 2; where the bad contacts of a turned supertile sit; S1 and S2 for classes 1 and 5.
- Any change of cells.
