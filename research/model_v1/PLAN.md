# model_v1: the marking as a variable (plan, revision 0)

Status: nothing run. Stages S0 to S5 below, each with a kill condition set here, before any run. Decisions M1 to M6
(Section 7) are open, with defaults. Written 28 December 2026.

## 0. Why model_v1, and what it is

The notes D1 to D12 list twelve directions. model_v1 takes the four that use one piece of code and answer one question,
and leaves the others for later models.

**The question.** A certified tiling has no freedom. Is the marking nevertheless a *variable*: something that can be
wrong locally at a price, that takes several values on a block of fixed cells, and that obeys a law where blocks meet?
The three possible answers lead to three different theories.

| answer | what the marking is | which notes continue |
|---|---|---|
| it can be changed locally at no cost | a gauge; the 4D markings are one theory | D6, D10 |
| it can only be changed at a price, and blocks have several states with a law on shared faces | a register with an energy, as in three dimensions | D1, D2 |
| a block has one state and every change costs the same | a constraint with nothing to vary | none of these; go to D5, D7 |

It is the first model here built on the tile's rule itself: no sum over histories, no matter on a graph, no time.

## 1. What changes from the other repository

| | `spectre-monotile-py` | model_v1 |
|---|---|---|
| the rule | Chair44's own decoration, used through child poses | the list P\* of `cert6.closure`, for any dimension |
| the register in 3D | three fillings of a block, found by search with Chair44 | the three fillings admissible under P\* (`first_facts.py`); to be shown the same |
| the law on faces | equal directors not normal to the face is the only defect | to be derived from P\*; a test of the whole pipeline |
| four dimensions | bare hierarchy only (`toymodel_v17`) | the certified markings of `n4/` |

## 2. Objects (Definitions)

- **Rule.** A dimension N, a frame assignment, and its closed set P\* of relative poses. For N = 3 the certified
  assignment of the paper. For N = 4 a class k of `n4/candidates4.py`.
- **Tile.** A pose (g, t): a signed permutation and a translation. Its cells are g applied to the chair's cells, moved by 2t.
- **Patch.** A finite set of tiles with disjoint cells. The level-n patch is all tiles of one level-n supertile.
- **Contact.** Two tiles that share a facet of a cell. Its kind is their relative pose. It is *good* if the kind is in P\*.
- **Violations.** H = the number of contacts that are not good. A certified patch has H = 0.
- **Re-marking.** Replacing a tile's frame g by g q with q an even permutation of the tile's own axes: the cells stay,
  the frame changes. 3 choices for N = 3, 12 for N = 4. All of S1 to S4 is about re-markings; moving cells comes later.
- **Block.** The cells {0..3}^N minus the 2^N corner cells: 2^N chairs in one position each, 3 or 12 frames each.
- **Interior.** A tile all of whose facets are covered by tiles of the patch. Only interior tiles are measured.

## 3. The questions, in order

1. **Is the mark a fixed bit at every size?** One tile's mark is determined by its neighbours (`first_facts.py`). Is the
   marking of a ball of radius r determined by the tiles outside it, for every r?
2. **What does a wrong mark cost?** For one tile, for two touching tiles, for a whole supertile re-marked by another
   solution: how many contacts go bad, and does it depend on what was changed and where?
3. **How many states has a block, and what is the law between blocks?** In three dimensions the answers are known from
   the other repository (3, and one sentence). They have to come out of P\* alone. In four dimensions they are not known.
4. **What does the tiling do with the rule's broken symmetry?** The rule has one transposition; the tiling contains every
   orientation. Frequencies of orientations, and what a tile sees of the split of its own axes.
5. **Does curvature force violations?** Only if 3 gives a law. On a complex with hinges of degree other than four, the
   least H and whether it is a sum over hinges.

## 4. Stages, each with its kill condition

Every stage is run for N = 3 first. The N = 3 rule is a published theorem; the N = 4 markings are our computation and
have not been reviewed. A stage that works for N = 3 and fails for N = 4 is reported as that.

- **S0. The core, and what is already known.** `m1_core.py`: load a rule and cache its P\* in a file; build a patch; the
  contact graph with kinds; H; re-markings; interior tiles; the block. Tests: the numbers of `first_facts.py` (24 and 192
  orientations; 3 fillings of the 3D block; 225 and 1362 interior tiles with one admissible frame each; all frames
  rotations), and `pair_ok` of the core against `cert3.Rules.pair_ok` on every pair of a level-2 patch.
  *Kill:* model_v1 does not start if any of those numbers is not reproduced.
- **S1. Erasure (D8).** Erase the marks of all tiles within r contacts of an interior tile; count the re-markings of
  the erased set that are good with each other and with the outside. Constraint propagation, then exact search on what
  is left. N = 3: r = 1 to 4 on level 4. N = 4: r = 1, 2 on level 3.
  *Kill for "the rule is a code":* some erased set of bounded size has more than one good re-marking, at a rate that
  does not fall as the patch grows. That is not a failure of the model: it is answer one of Section 0, and S2 then
  studies those free re-markings.
- **S2. The price list (D6).** (a) One interior tile given each wrong frame: H, by the tile's position in its supertile.
  (b) Two touching tiles re-marked together: is any pair cheaper than its two singles? (c) All tiles of one level-m
  supertile re-marked as another solution would mark them (N = 3: the two other certified assignments; N = 4: a class
  that differs in one child): H against the surface of the supertile, for m = 1, 2, 3, and against the direction of each
  face.
  *Kill:* every re-marking costs a number of contacts that does not depend on what was changed or where (one price
  per tile, additive, no structure on walls). Then violations carry nothing and answer three of Section 0 holds.
- **S3. The block and the law on faces (D1).** N = 3: the 3 fillings; two blocks sharing a face in each of the three
  directions, all 9 pairs of states: which have H = 0, and H otherwise. *Prediction to test:* H ≠ 0 exactly when the two
  states are equal and their director is not normal to the face. N = 4: the number of fillings of the block by a
  transfer matrix over one axis of the 4-cube graph (each chair touches four others); its orbits under the rotations
  that fix the block; then pairs of blocks across each of the four directions.
  *Kill:* the N = 4 block has one filling; or it has so many that fillings are not a variable on blocks (more than
  12^8, the square root of all re-markings); or H between two blocks is not a function of their two states.
  *Check that is not a kill:* if N = 3 does not reproduce the director law, the P\* of the paper and Chair44's own
  decoration define different registers, and that is a result about the two rules.
- **S3b. The chair-level model in 4D (added after S3, before its runs).** One site per chair on (2L)^N sites, periodic,
  12 frames per site (3 for N = 3), links alternately inside a block (hard: the contact must be in P\*) and across a face
  (D: one unit if the kind does not occur in supertiles). Known before writing this: every contact table is the same
  when read by which of a chair's own axes lies along the contact. Questions: (a) is the contact a single law in the two
  chairs' own axes, the same for every direction and place? (b) the least D on a torus, by SAT; (c) with D as energy at
  inverse temperature beta, is there an ordered phase? N = 3 is run through the same code first, against the director
  model.
  *Kill for (a):* more than one law is needed. *Kill for (b):* least D per site does not vanish on any torus tried: the
  register is then frustrated, and D is not a defect count above a perfect state. *Kill for (c):* energy per site smooth
  and the same at two sizes for all beta, with no peak of the specific heat growing with size and no order parameter:
  then the 4D register is a disordered medium and carries no long-range field.
- **S3c. One axis as time (added after S3b, before its runs).** (a) Read as "the space axis paired with time", is the
  pairing a director on a space slice, that is, does its law see directions as the 3D law does?
  *Kill:* the cost of a wall between two pairings is the same for every direction of the wall. (b) Reflection positivity:
  a reflection of time reverses the chirality of a site, so it needs a map of frames that reverses chirality and keeps
  the law. With such a map, is the kernel of the links cut by the reflection plane positive semidefinite, for planes
  through the blocks and for planes between them? If so for one kind of plane, the model has a Hilbert space and a
  self-adjoint step of time. *Kill:* a negative eigenvalue for both kinds of plane at the beta of the ordered phases.
- **S3d. The 3D model with one axis as time (added after S3c, before its runs).** One director per block, a pair of
  neighbours along axis a costs J when equal and not a (J = 4 beta in units of D). This is a theory in 2 + 1 dimensions.
  Known from the other repository (toymodel_v16, S24): staggered order near J = 1.45, a growing correlation length, a large
  quartic anisotropy. Questions: (a) the exact step of time: is it self-adjoint, and what is the sign of its spectrum?
  (b) is the transition continuous, and is its class that of the three-state Potts antiferromagnet, O(2)? (c) in the
  ordered phase, is the angle of the staggered order free on large scales (a light field)? (d) the law ties the director
  to directions of space: does that tie survive at large scales?
  *Kill for (b):* two separate peaks that sharpen with L. *Kill for (c):* the angle is pinned more strongly as L grows
  just below the transition. *Reading of (d), fixed now:* the ratio of the correlation of the component along the wave
  vector's own axis to the one across it, at the smallest wave vector; going to 1 with L means the tie dies out.
- **S4. Orientations (D3).** The 24 × 24 and 192 × 192 matrices that take the distribution of frames at one level to the
  next; their spectra; the stationary distribution. Then, in each tile's own frame, the distribution of the axis along
  which each of its contacts lies.
  *Kill:* the stationary distribution is uniform and the contact statistics are the same for all four of a tile's own
  axes. Then the rule's split of the axes leaves no local trace.
- **S5a. Hinges at the critical point of the 3D model (added after S3d, before its runs; replaces S5 for N = 3).** Known from
  the other repository (toymodel_v16, S6 to S9): every closed orientable 3-manifold carries the register; the law has no
  curvature term of its own; summed over directors it induces a hinge term, non-universal, with an unconverged size. Not
  known: what happens at the critical point J = 1.444 of S3d. Setting: n sheets of a torus joined crosswise along a slit
  of width r in the plane y = 0; its two edges, along z, are hinges of deficit -360 (n - 1) degrees. F(r) = -ln Z(r) +
  ln Z(0), per unit length. With y as time and n = 2 this is the Renyi-2 entropy of a strip of width r. Questions:
  (a) does F(r) go to a constant, twice a hinge tension, or grow with r? (b) is there a long-range force dF/dr at the
  critical point, scaling as L^-2 g(r/L), that is absent away from it? (c) is F linear in the deficit, as a Regge term
  is: F_3 = 2 F_2? (d) in the ordered phase, does the tension depend on how the director state lies to the hinge?
  *Kill for (a):* dF/dr does not fall with r. *Kill for (b):* L^2 dF/dr at fixed r/L goes to zero as L grows at
  J = 1.444, or behaves the same at J = 1.0. *Kill for (c):* F_3 / F_2 differs from 2 by more than its error.
  *Kill for (d):* the tensions of the three states agree within errors.
- **S5b. Hinges that move (added after S5a, before its runs).** All two-sheet covers of the torus branched along lines between
  the blocks: a variable U = 0, 1 on every link says whether it changes sheet. A square with an odd number of changes is
  a unit of hinge, deficit -360 degrees; hinges are closed lines and may bend, meet, appear and vanish. Weight:
  exp(-J D - mu_a (length of hinge along axis a)); mu is the bare Regge coefficient, 2 pi kappa. J = 0 is Z2 gauge theory in
  three dimensions. Questions: (a) in an ordered director state, do moving hinges avoid the missing director's axis?
  (b) do hinges act back: with hinges made cheap along one axis only, do the three classes of ordered state stop being
  equally likely, and in the direction S5a implies (missing director along the cheap axis less likely)? (c) does the
  critical point of the directors survive when the geometry fluctuates?
  *Kill for (a):* hinge densities along the three axes agree within errors in every ordered state. *Kill for (b):* the
  class shares stay at 1/3 within errors, or move the other way. *Kill for (c):* at every mu where hinges fill more than 1%
  of the squares, the director transition is a jump or is gone.
  Positive deficits need complexes other than covers and are left for a later stage.
- **S5c. The director on the slices of the 3+1 engine (added after S5b, before its runs).** The slices of toymodel_v16's history
  engine are cube complexes, and its S8 and S9 give one director per cube, so the map is exact. First with the geometry held
  fixed. *Prediction, from carrying the ordered state of S3d around an edge where k cubes meet:* for even k it returns to itself; for odd
  k (deficit an odd multiple of 90 degrees) it does so only if the missing director lies along the edge. Questions: (a) is the
  prediction exact? (b) how common are odd edges on the engine's slices, and can a slice carry D = 0? (c) do directors
  order in any way on the slices, measured by the overlap of two independent copies on the same slice, which sees every order,
  staggered or not? (d) if not, does order come back when each cube is divided into m^3 cubes, so that curvature lies on lines
  far apart?
  *Kill for (a):* an ordered state with its missing director off an odd edge has the same energy as one along it. *Kill for (c),
  meaning that S3d's continuum limit does not carry over to the engine:* N <overlap^2> stays bounded as N grows, at every J.
- **S5d. Directors that act on the engine's geometry (added after S5c, before its runs).** The history engine of toymodel_v16
  (thin steps, delta = -1) with c copies of the director field on every slice, slices not coupled in time. A move that replaces cubes
  sums over all directors of the new cubes, so the joint weight is sampled exactly. Reference: 86% to 89% of edges odd without matter.
  Questions: (a) does one copy lower the share of odd edges? (b) do c = 2, 4, 8 copies? (c) does order appear on the slices, by the
  overlap of two copies? (d) control: with a term put in by hand that favours four cubes at every edge (CAUSAL_G of S39 there), how
  smooth must slices be before directors order?
  *Kill for "matter smooths space by itself":* one copy lowers the share of odd edges by less than 0.05 at every J. *Kill for the route as
  a whole:* with eight copies the share stays above the value at which (d) shows order, and N <overlap^2> stays bounded.
- **S5. Curvature (D2). Only if S3 gives a law.** The smallest closed complexes with hinges of degree 3 and 5 (in 3D
  the ones already used in the other repository; in 4D the boundary of the 5-cube), blocks with states, H minimised
  exactly or by annealing.
  *Kill:* H = 0 is reachable on a complex with hinges of degree other than four; or the least H is not a sum of terms
  local to hinges; or it is a function of the block states alone, as in 3D.

S0 to S2 are short and exact. S3 decides whether there is a four-dimensional register. S5 is the stage that could
connect to an action and is the first that needs complexes other than a patch of the tiling.

## 5. What would count as progress

1. The marking of any ball fixed by its outside, in 3D and 4D (S1): the rule is a code, with a statement of how the
   determination propagates.
2. A price list with structure (S2): kinds of violation, and a wall between two solutions with a price per face.
3. The director law of three dimensions derived from P\* alone (S3, N = 3).
4. A number of states for the 4-cube and a law on its faces (S3, N = 4).
5. A local trace of the rule's 2 + 2 split in every tile's own frame (S4).
6. A least H on curved complexes that is local to hinges (S5).

Any of 1 to 5 failing as its kill condition says is a result and is reported as such.

## 6. Known risks, before starting

- **The N = 4 markings are unreviewed.** Hence N = 3 first in every stage, and every N = 4 statement labelled with its class.
- **Which class.** There are 36 classes and more around them. A result may hold for class 0 only. S2(c) and S3 are
  repeated for classes 1 and 5 before anything is said about "the 4D rule".
- **Patches have surfaces.** A level-n patch is a chair-shaped region, and most of its tiles are near the surface: 225 of
  512 are interior at level 3 in 3D, 1362 of 4096 in 4D. Erased sets and re-marked supertiles must have their whole
  neighbourhood inside the patch; where a result depends on the level, it is reported at two levels.
- **Sizes in four dimensions.** Level 3 is 4096 tiles and seconds; level 4 is 65 536 tiles and needs the contact graph
  built once and stored. Exact counts can blow up (the block passed 3 000 000 partial fillings after 11 of 16 chairs).
  Where an exact count is out of reach, a bound is reported as a bound.
- **Re-marking is not the whole freedom.** S1 to S4 keep the cells. A tiling can also differ in its cells (the bare chair
  tiles space in many ways). Refilling an erased region with tiles in any position is left to a later stage, and no
  statement about "free bits" from S1 is complete without it.
- **H counts contacts, not energy.** All contacts are given the same price. A physical decoration would not. Results that
  depend on the count being unweighted are marked.
- **The prediction in S3 may be wrong for a simple reason.** Chair44's law was found for its own contact classes; P\*
  has 44 poses where the hierarchy has 30. The comparison is of two rules, and the plan does not assume they agree.

## 7. Decisions for the author

- **M1. The 3D rule.** The certified assignment of the paper's Figure 2 (default). Tsiokos' own child poses are its
  conjugate by a cyclic permutation of the axes and give the same results up to renaming.
- **M2. The 4D rule.** Class 0 of `n4/candidates4.py` (default), then classes 1 and 5 where Section 6 says so.
- **M3. Whether to run N = 4 stages before the author of the paper has replied.** Default: yes, labelled as in Section 6.
- **M4. Language.** Python, importing `chairN.py`, `cert3.py`, `cert6.py` and `n4/` unchanged (default). C only for a
  stage that takes more than about ten minutes in Python, and then checked against the Python on a small case.
- **M5. Layout.** `research/model_v1/`, modules `m1_*.py`, one `results_*.json` each, tests with `--tests`, a `README.md`
  with one section per stage in the labels of `research/README.md`. P\* cached in `model_v1/cache/` and not committed.
- **M6. Order.** S0, then S1 and S2 in one step (they share everything), then S3, stopping for the outcome; S4 at any
  time (it is independent); S5 only on a law from S3.

## 8. Modules planned

| module | stage | what it will do |
|---|---|---|
| `m1_core.py` | S0 | rules, patches, contact graph with kinds, H, re-markings, interior tiles, the block; tests against `first_facts.py` and `cert3.Rules` |
| `m1_erase.py` | S1 | erased balls and their admissible re-markings |
| `m1_price.py` | S2 | single tiles, pairs, re-marked supertiles; walls |
| `m1_block.py` | S3 | fillings of the block, their orbits, the law across a face |
| `m1_orient.py` | S4 | the frame-to-frame matrices and the contact statistics in a tile's own frame |
| `m1_curved.py` | S5 | complexes with hinges, minimal H |

## 9. Sources (by name only; none opened for this plan)

Matching rules and local derivability of substitution tilings (Goodman-Strauss). Defects of matching rules in
quasicrystals. Regge calculus. The Penrose tiling as a code (Li and Boyle). To be read and checked before anything is
quoted beyond this plan.

## 10. Outcomes

Details and numbers: [`README.md`](README.md).

- **S0.** Done. The numbers of `first_facts.py` are reproduced. Kill condition not met.
- **S1.** Done for N = 3 (r = 1 to 4) and N = 4 class 0 (r = 1). Every erased ball has one marking, found by propagation
  alone. A whole patch with all frames erased has 3 (N = 3) or 12 (N = 4) markings, which are the patch turned as a
  whole. Kill condition for "the rule is a code" not met: answer one of Section 0 holds for re-markings.
- **S2.** Done. Kill condition not met (prices depend on what and where, and do not add). Result 2 of Section 5 is
  **negative**: there is no wall with a price per face. Turning a supertile of any size measured costs a fixed number of
  contacts (2 or 4 for N = 3; 2, 10, 12 or 15 for N = 4 at level 2). For N = 3 the turn changes only the 2^m tiles on
  the supertile's diagonal, and those tiles are a three-state chain with one unit of H per change of state.
- **Correction to S2(c).** "Re-marked as another solution would mark them" is not defined under one rule. It was
  replaced by turning the supertile by a rotation of its own cells.
- **S3.** Done. N = 3: the prediction holds as a law for D (contacts in P\* of a kind no supertile contains), not for H:
  under P\* every pair of blocks fits across every face. The plan did not have this distinction; 30 of the 44 kinds of
  P\* occur inside supertiles (88 of 228 for N = 4 class 0). N = 4: **kill condition met.** The block has
  15,610,118,760 markings, more than 12^8; fillings are not a variable on blocks. The variable in 4D is the frame of
  each chair, with a hard condition inside the block and D across faces.
- **S3b.** Done, no kill condition met. (a) One law for all contacts, the same for N = 4 classes 0, 1 and 5. (b) D = 0
  states exist. (c) Two ordered phases: one pairing of the four axes everywhere (beta about 0.185 to 0.55), then a
  checkerboard of pairing blocks and axis blocks. This corrects S3: 82.5% of the 4D block's markings carry one of three
  block states. The plan's comparison of N = 3 with the director model was made only as an exact check at L = 2.
- **S3c.** Done, **both kill conditions met for the full 4D model.** (a) A wall between pairings costs the same in every
  direction: the pairing is not a director. (b) The full model is not reflection positive for either kind of plane. The
  model restricted to pairing blocks is, for planes through the blocks, and has a self-adjoint step of time with three
  states per block of space. Its transition is a jump (beta 0.168 to 0.1685, L up to 10), so it has no continuum limit there.
- **S3d.** Done. (a) The step of time is self-adjoint with a negative second eigenvalue; two steps are positive. (b) Kill
  condition not met: the transition is continuous, J = 1.444, nu = 0.70 +- 0.02; whether it is O(2) is not decided.
  (c) **Kill condition met** from J = 1.55 up (1.50 not resolved): the angle is pinned at long distance, so the ordered
  phase has a light field, not a massless one. (d) The tie to directions of space stays near 3.4 at the transition up to
  L = 48. All of this is 2 + 1 dimensional.
- **S5a.** Done. (a) A hinge has a finite cost (kill not met). (b) At J = 1.444 two hinges attract with a force that scales as
  L^-2 g(r/L) for L = 8, 16, 24, and not at J = 1.0 (kill not met); any critical field does this. (c) **Kill condition met:**
  F_3 / F_2 = 1.605 +- 0.010, not 2, so the induced term is not linear in the deficit. (d) In the ordered phase a hinge along the
  missing director costs two to three times more than along the others (kill not met).
- **S5b.** Done, no kill condition met. (a) Moving hinges are about 1% rarer along the missing director's axis, in every ordered
  state. (b) Hinges cheap along one axis make the state with that missing director rarer (0.250 +- 0.020 against 1/3 at L = 12),
  dear ones more frequent (0.497 +- 0.028). (c) The director transition stays continuous with 10% and 35% of the squares
  carrying a hinge, at lower J (1.375, 1.33). The curvature is a Z2 gauge field with no long-range field of its own.
- **S5c.** Done. (a) The prediction is exact: edges with an odd number of cubes admit only the ordered states whose missing director lies along
  them. (b) 86% to 89% of the edges on the engine's slices are odd; every slice still has a state with D = 0. (c) **Kill condition met:** n
  <overlap^2> stays between 1 and 3 from 314 to 1222 cubes at every J, so S3d's continuum limit does not carry over to the
  engine. (d) Dividing each cube into m^3 brings order back in part (m = 3, 4).
- **S5d.** Done. (a) **Kill condition met:** one copy lowers the share of odd edges by less than 0.01 at every J (0.827 +- 0.002 to
  0.824 +- 0.003 at J = 2.5). (b) Eight copies: 0.814 +- 0.006, runs not in equilibrium. (c) No order anywhere. (d) The control never ordered
  (best share 0.73, mean edge degree stuck near 3.6), so the second kill condition cannot be judged as written; the route has no support.
- **Not done.** N = 4 erasure at r = 2; S1 and S2 for N = 4 classes 1 and 5; S4, S5.
- **Note made before S3.** Prices of touching tiles on different diagonals do not add
  (708 of 1915 pairs, N = 3), so the law between blocks may be a law between chains.

## S6. Directors on spaces with only even edges (written 31 December, before any run)

*The space.* If every edge joins an even number of cubes and every loop shrinks, cubes have two colours and axes have names (paper, last
proposition of the section on curvature). Then the sides of a cube have names too: reflect the names at each face, and a turn around an even edge brings them
back. So the space is n cubes, half of each colour, and six perfect matchings between the colours, one for each side x0, x1, y0, y1, z0, z1. An
edge is a cycle that alternates between two sides of different axes, so it is even by construction. A vertex is a component of three sides, one of each axis;
the space is a manifold if every such component is a sphere. A flat torus with even sides is of this form too.

*The moves.* Take two faces of the same side, a-b and a'-b', and join a-b', a'-b. Allowed only if the two squares together are a disc: they
share one edge, two adjacent edges, or three edges, and the vertices away from the shared edges are different. Cutting along a disc and closing the cut the other way keeps the topology.
The number of cubes never changes. V changes by -2, 0, +2. Not proved: that the moves reach every space of the same topology.

*The weight.* exp(lambda V - gamma sum over edges (k/2 - 2)^2) times exp(-J D) for the directors. At fixed n, lambda V is Regge's action.
The directors act on the space and the space on them.

*Questions.* (a) At which (lambda, gamma) does the space fluctuate, and what is its dimension (how the mean distance grows with n)?
(b) Do the directors order, now with one order parameter for the whole space: m = sum of (+1 or -1 by colour) e_t / n?
(c) Is there a region where both hold?

*Kill.* The line of even spaces ends if, at every (lambda, gamma) where the density of hinges stays finite as n grows, n <m^2> does not grow with n
for any J up to 6; or if order appears only where the space is not three-dimensional at long distance or not fluctuating (hinge density going to
zero with n). *Success* needs n <m^2> growing in proportion to n over at least a factor of 8 in n, at a point where the hinge density is finite and does
not fall with n and the distances grow as n^(1/3) within errors. *Checks first:* every reachable space of 4 and 6 cubes against its exact weight; manifold, Euler number and first
homology after long runs; J_c = 1.444 on the frozen flat torus; two starts for the three-sphere.

*Outcome (31 December).* The checks passed. (a) Three kinds of space: crumpled, tree-like (dimension 1.8 to 1.9), and flat with rare hinges; the first two are separated by a jump. (b) Yes on the crumpled
and the flat ones: n <m^2> grows in proportion to n up to 4096 cubes. No on the tree-like ones. (c) No region where the space is three-dimensional and fluctuates at long distance. **The kill condition is met in its second form.** The
success line was met to the letter by the flat space with hinge density 1 in 10^4, which is not what it was meant for: it should have asked for fluctuation at long distance. Not planned: the directors move
the jump from lambda = 1.05-1.1 to 0.95-1.0. *Next, if wanted:* the same moves on histories, with space and time kept apart (causal), which is what cured the same two phases for triangulations.
