# research/: directions towards quantum gravity from the marked chair

Notes by Brent Hartshorn, James Lockwood and Tristan Romanov, started 28 December 2026. Nothing here is a result about
gravity. Each note states a direction, what is already exact, the first computation, what it costs, and the outcome that
would end it. The notes are for choosing what to do next.

## Where we start from

1. **Three dimensions.** The chair C_3 with its frame marking is a strongly aperiodic monotile (Chair44; Theorem A of
   arXiv:2610.00916). Exactly three frame assignments pass, one orbit of the cyclic permutation of the axes.
2. **Four dimensions.** `n4/` holds 72 frame assignments of C_4 for which C1 and C2 hold by `cert6.py` unchanged and C3 holds
   by its functions in a different order and by a port to C. As of this date that is our computation, not yet reviewed
   by the author of the paper. Every note that uses it says so. Around the 72 there are many more that pass.
3. **The engine and the wall** (in https://github.com/brentharts/spectre-monotile-py). A sum over foliated histories of
   cubulated three-spheres gave a blob and a stalk and no four-sphere scaling (`research/toymodel_v16`). The later work
   (`toymodel_v20`, `toymodel_v21`) took the route of Jacobson's argument: matter supplies a first-law value on a cut; the
   geometry has to answer. On a lattice with lengths it cannot (a uniform stretch has a mass). On a graph without lengths
   it can, curvature is exact counting, and it has a fixed price; but for free fermions at half filling energy is not a
   source of curvature of one sign.

So we have a substrate with exact rules in four dimensions and a list of things a geometry must do that no model of ours
does yet. The notes ask what the four-dimensional tile can contribute to that list.

## Facts computed for these notes (`first_facts.py`, 20 s)

- **Exact.** The child frames of each of the 36 classes generate all 192 rotations of the 4-cube; those of the certified
  N = 3 assignment all 24 rotations of the cube; those of the canonical N = 4 assignment only 16. A tile at level n has
  frame h_1 h_2 ... h_n, so in a certified tiling every orientation occurs.
- **Exact.** The 4×4×4 block minus its corner cells is tiled by 8 bare chairs in one way. With frames, and every contact
  required to lie in the certified P\* (44 poses), there are exactly **3** fillings. This is the three-state register of
  the cube complexes of `spectre-monotile-py`, obtained here from the paper's rule alone.
- **Exact.** In a certified tiling every frame is a rotation (512 of 512 tiles at level 3 in 3D, 4096 of 4096 in 4D): the
  mirror image of the marked tile never occurs.
- **Exact.** Given its neighbours, a tile's frame is determined: exactly 1 of the 3 frames with its cells is admissible
  for each of 225 interior tiles in 3D, and exactly 1 of 12 for each of 1362 in 4D (first class). Interior tiles touch 7
  or 8 others in 3D and 9, 10 or 16 in 4D.
- **Open.** The same count for the 4×4×4×4 block and the first class passes 3 000 000 partial fillings after 11 of the 16
  chairs. It is large or needs a better method (D1).

## The directions

| note | one line | first computation | ends if |
|---|---|---|---|
| [D1](D1_register_on_4cubes.md) | a register on the 4-cubes of a closed complex, as in three dimensions | count the marked fillings of the 4D block; then the law on shared faces | the count is 1, or there is no law local to faces |
| [D2](D2_frames_as_tetrads.md) | a frame marking is a discrete tetrad; on a curved complex the rule must break at hinges | defects forced by one hinge of degree 3 or 5, against the deficit angle | the defect count is not a function of the deficit |
| [D3](D3_isotropy_and_time.md) | no marking is isotropic, yet every orientation occurs: where does a time axis come from? | orientation frequencies; which axis pairs the rule distinguishes | all four axes are statistically alike and nothing local tells them apart |
| [D4](D4_slices.md) | three-dimensional layers of the 4D tiling: rigid space, loose time? | do the chairs of a layer obey a 3D rule? | no layer's contacts lie in any closed 3D set |
| [D5](D5_hierarchy_as_bulk.md) | the supertile tree as a bulk over the tiling; cuts through it | minimal cuts of the tree for a ball, against its surface | cuts scale as volume, or are trivial |
| [D6](D6_violations.md) | breaking the rule locally: gauge freedom, or particles with a price? | cost of re-framing one tile in a level-3 patch | every local change costs the same whatever it is |
| [D7](D7_graph_without_lengths.md) | the contact graph as the geometry of `toymodel_v21`, now with a rule | matter on the contact graph of a 3D patch: cones? area law? | no area law, or nothing distinguishes it from a cubic lattice |
| [D8](D8_rule_as_code.md) | the rule as a code: marks are fixed bits; erasure and forming (`toymodel_v20`) | markings of an erased ball given the outside | a bounded ball has more than one |
| [D9](D9_address_and_arrow.md) | the address has N bits a level; time is 2-adic; the rule has a handedness | word statistics up and down an axis, with marks | the marked film is as reversible as the bare one |
| [D10](D10_what_gravity_cannot_see.md) | markings share their cells, so a rule built on mass density cannot reduce them (`toymodel_v18`) | E_Δ between two fillings of a 3D block with the real decoration | it is as large as for tilings that differ in their cells |
| [D11](D11_mass_from_the_tile.md) | Lockwood's mass from signed hops, on the contact graph | classes of contact in P\*; a gap against their ratios | no orientation from the rule, and no gap for any ratios |
| [D12](D12_frequencies.md) | patch frequencies: probability as counting with no choice of measure (`toymodel_v20` S13) | the 15 enclosure frequencies in 3D, exactly | conditional frequencies are a product measure |

Order we would take them in: D1 (short, exact, decides whether there is a four-dimensional register at all), D8 and D6
together (the same code: what an erased region can be refilled with, and what a wrong mark costs), D3 (one matrix), then
D2, which is the one that could connect to an action. D4, D5, D7 and D9 to D12 are independent of those.

## Models

- [`model_v1/`](model_v1/PLAN.md): the marking as a variable. Takes D8, D6, D1 and D3, then D2, in six stages with kill
  conditions. Done; outcomes in its `README.md`.
- [`model_v2/`](model_v2/PLAN.md): a lapse that fluctuates over a plane of towers (S10 of model_v1, from a strip to a plane). T0 to T3 done: the stiffness 3/8 holds in
  one, two and three dimensions; the directors have no critical point at f = 1 with free sides,
  but order near J = 2.8 when every side is closed and no weight is left to choose (T3b; whether that change is continuous is open).
  A disc of more energy slows the lapse in and around it, within 20% of the prediction (T4).

## How the notes meet the walls of the other repository

| wall, and where it was found | note | what the tile offers |
|---|---|---|
| energy is not a source of curvature of one sign (`toymodel_v21` S4) | D6, D7, D2 | bonds that carry rotations and a rule with a handedness; excitations with kinds |
| the geometry needs a variable with no mass that is not a lapse (`toymodel_v20` S7) | D1, D10 | markings: variables on fixed cells, invisible to anything that couples to the cells |
| no rule has reduction, equivalence and bounded energy together (`toymodel_v18` S20) | D10 | a sector that a rule built on mass density does not touch |
| the 4D hierarchy is not a record of events at a rate; its arrow is a boundary condition (`toymodel_v18` S6) | D9 | an address with N bits a level, and a handedness that is not an arrow |
| flips fix neither a time nor an amplitude (Lockwood's note) | D11, D12 | hops labelled by the rule; weights that are frequencies |
| the sum over histories gave no four-sphere scaling (`toymodel_v16`) | D4, D1 | slices that are chair-and-cube tilings joined by a rule, not arbitrary cubulations |
| events fix the initial state; forming is volume to area (`toymodel_v20` S5, S9) | D8, D9 | marks are fixed bits exactly; what is free is the address |

## Conventions

- Labels as in the other repository: **Exact** (identity, proof, exhausted search), **Numeric** (a number on a finite sample),
  **Argument** (a deduction with its unproved step named), **Hypothesis**, **Negative**.
- Every direction has a kill condition written before its first run.
- Sources are named, not quoted, until someone has opened them; each note lists what it has not read.
- Code goes beside the notes as `research/dN_*.py`, importing `chairN.py`, `cert3.py`, `cert6.py` unchanged and `n4/`.

## What we would not do

- Read the 4D tiling as spacetime with one axis called time by hand. The engine did that with slices and got no scaling.
- Claim a continuum limit from a hierarchy with inflation 2: its spectrum is limit-periodic, not that of a manifold.
- Build on the 72 before the review, in any way that cannot be redone with the N = 3 rule.
