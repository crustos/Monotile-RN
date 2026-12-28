# D9. The address of a tile: N bits a level, 2-adic time, and handedness

## The address

A tile in a hierarchical tiling has an address: which child of its supertile it is, which child that supertile is, and
so on. There are 2^N children, so the address is **N bits a level**, exactly: 3 in three dimensions, 4 in four. A tiling
with a marked tile is one infinite address, up to changing finitely many digits. (Exact, by the unique hierarchy.)

A patch of radius r around the tile fixes the digits up to the level whose supertiles have size r, about log₂ r levels,
so N log₂ r bits. Every further factor of two in what one sees fixes N more bits. Nothing else is free: by D8 the marks
inside are fixed bits.

This is `toymodel_v20`'s picture with the roles made exact. There, events fix bits and the initial state given the
record is the circuit run backwards. Here, to see further is to fix the next digit, and the digits not yet seen are the
largest scales. "The beginning" is the top of the address.

## 2-adic time

- **Exact (`toymodel_v18` S6).** Read along one axis, the events of the bare 4D hierarchy occur at 2-adic times: the
  number of tiles centred at time t depends only on the 2-adic valuation of t. The film is reversible in the limit: the
  excess of forward over backward notches is 2ⁿ among 16ⁿ, and the whole arrow is a boundary condition at the largest
  scale. The hierarchy is not a record of events at a rate.
- So the hierarchy has an order (the level) that is not the order of any axis, and along an axis it has no arrow.

## Handedness

- **Exact (`first_facts.py`).** In a certified tiling every frame is a rotation: all 512 tiles of a level-3 patch in 3D
  and all 4096 in 4D have determinant +1. The mirror image of the marked tile never occurs.
- **Exact.** The reflection of one axis maps a certified tiling to a tiling by the mirror tile, which obeys the mirrored
  rule and is not a tiling of this rule. Two reflections are a rotation, and every rotation of the 4-cube occurs (D3).

So reversing one axis alone, time or space, is never a symmetry, not even statistically, while reversing two together
may be one statistically. In the language of a field theory: T is broken and so is P, PT is not. That is a handedness,
not yet an arrow: it does not say which way along the axis is forward.

## Questions

1. Does the handedness show in anything that does not name the mirror tile? The kinds of contact (elements of P\*) read
   up an axis and read down it: is the multiset of words the same after exchanging each relative pose for its inverse?
   For the bare hierarchy the asymmetry of three-letter words fell by 8 a level (v18 S6). With marks, does it stay finite?
2. The address as time. One step up the address doubles lengths. Is there a quantity that grows by a fixed amount per
   level for every tile, a clock that all tiles read alike (v18 S1 needed all matter to read one clock)?
3. In four dimensions the central child and the corner child v = 0000 have the same frame in the 36 classes. Which digits
   of the address change the frame and which do not? Those that do not are free of the marking: a candidate for a
   direction along which nothing happens.

## First computation

Question 1: v18's word statistics along the columns of a level-3 marked patch, with the contact kind as the letter.

## Ends if

The marked film is as reversible as the bare one: the asymmetry of words falls with the level at the same rate. Then the
handedness is carried by the names of the tiles only and has no dynamical content.

## Not read

2-adic odometers and the maximal equicontinuous factor of limit-periodic tilings. Named only.
