# D12. Frequencies: probability as counting, with no choice of measure

## The idea

`toymodel_v20` reads Born's rule as counting (S13): a condition on the whole history, and weights that are numbers of
histories. The difficulty of any such reading is the measure: what is counted, and why uniformly.

A hierarchical tiling has no such freedom. Every finite patch that occurs has a frequency, the same in every tiling of
the class, computed from the substitution by linear algebra. There is exactly one way to choose "a place at random"
that is invariant under moving, and it gives those frequencies. (This is unique ergodicity; it is standard for
primitive substitutions and is taken here as known, not proved.)

So the rule comes with a probability distribution over what an observer at a random tile sees around it, with no
further input.

## What is exact already

- The enclosures of a tile: 33 complete ones in three dimensions, of which 15 are live. In four dimensions (first class)
  156 131 complete ones, of which at most 36 031 can be live. The live ones are what occurs.
- The orientations: all 24, or all 192, occur (D3).
- The address has N bits a level (D9), and a place at random is a random address: each digit uniform over the 2^N
  children. The frequencies are the push-forward of that measure.

## Questions

1. **The distribution over enclosures.** The frequency of each of the 15 live enclosures in 3D, exactly. They are
   rational, since the substitution matrix has integer entries and leading eigenvalue 2^N. Its entropy is the number of bits
   an observer learns by looking at its neighbours: bits per tile of the tiling's "appearance", against the zero entropy
   of the tiling itself.
2. **Conditional frequencies as transition weights.** Given the enclosure of a tile, the distribution of the enclosure
   of its neighbour in a given direction. That is a stochastic matrix fixed by the rule: a candidate for the "weights put
   in by hand" of v18's Rule J and for the amplitudes that Lockwood's flips did not supply (his point 1: counting the
   shortest histories gives neither a time nor an amplitude).
3. **Does counting reproduce anything quadratic?** Born's rule is a square. Frequencies of patches in a substitution
   tiling are components of a Perron eigenvector, and pair correlations are quadratic in amplitudes of the diffraction.
   Is there a natural amplitude (the Fourier coefficient of the tiling at a Bragg peak, which exists and is 2-adic here)
   whose square is a frequency?
4. **The large-enclosure limit.** In 4D the number of live enclosures is in the tens of thousands. Its distribution may be
   far from uniform. A few enclosures carrying most of the weight would be the effective local states.

## First computation

Question 1 in 3D: classify the enclosure of every interior tile of a level-5 patch (32 768 tiles) and read off the 15
frequencies; then derive them exactly from the 8 × 8 substitution on child types extended to enclosure types. A day.

## Ends if

Nothing ends this direction as a census. As a source of weights for dynamics it ends if the conditional frequencies of
question 2 are those of independent choices (a product measure), since then they carry no more than the address digits.

## Not read

Unique ergodicity of primitive substitution tilings (Solomyak; Radin) and the diffraction of limit-periodic structures
(Baake, Moody, Schlottmann; Baake and Grimm). Named only.
