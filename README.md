# Charged static black holes with a cosmological constant Λ ≥ 0: if any mode grows, a mode with l = 2 grows

**Arhan Canli** (Quantavane). Preprint, version 1.0, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

Charged static black holes with a positive cosmological constant are unstable in D ≥ 7 dimensions if the charge is large. Konoplya and Zhidenko discovered this numerically in 2009. Each spherical harmonic l that can grow has its own critical charge. This paper compares them.

## Result
**Theorem.** Let D ≥ 4, Λ ≥ 0, and let the horizon be a round sphere, with any charge up to and including the extremal one.
- If the black hole has any growing mode, then a scalar-type mode with l = 2 grows.
- For D ≥ 7, Λ > 0 and a given ratio r_h/r_c of the event horizon and the cosmological horizon, the critical charge of l = 2 is strictly smaller than the critical charge of every other harmonic that has one: Q₂ < Q_l < Q_ext.

What each case rests on:

| D | source |
|---|---|
| Λ = 0, all D | no mode grows: [version 3.1 of an earlier preprint](https://github.com/arhancanli/quantavane-charged-black-hole-stability), Theorem 1; without charge [another one](https://github.com/arhancanli/quantavane-black-hole-stability) |
| 4, 5 | no mode grows: Kodama and Ishibashi |
| 6, 7 | only l = 2 can grow: the same earlier preprint, Theorem 6 |
| 8 to 17 | a proof on paper that reduces the statement to inequalities, and two interval-arithmetic programs that verify them |
| 18 and higher | the same proof, and two programs that treat 1/(D−2) as an interval |

The existence of one critical charge for each harmonic is also taken from the earlier preprint.

## What was known
The order of the harmonics is not a finding of this paper. K. Tanabe ([arXiv:1511.06059](https://arxiv.org/abs/1511.06059), eq. (3.10)) gave all critical charges at leading order in 1/D and noted that the one of l = 2 is the smallest; B. Chen and P.-C. Li ([arXiv:1703.06381](https://arxiv.org/abs/1703.06381)) found the same order in this limit. R. A. Konoplya and A. Zhidenko ([arXiv:1309.7667](https://arxiv.org/abs/1309.7667)) stated from numerical work for D up to 11 that higher multipoles are more stable. O. J. C. Dias and J. E. Santos ([arXiv:2005.03673](https://arxiv.org/abs/2005.03673)) listed the harmonics that grow for D = 6 to 11 and found that at extremality lower l grow faster. What is added is a proof for given D ≥ 8. The method uses the master equations and the S-deformation of H. Kodama and A. Ishibashi ([arXiv:hep-th/0308128](https://arxiv.org/abs/hep-th/0308128)) and the static solution as a deformation (M. Kimura and T. Tanaka, [arXiv:1805.08625](https://arxiv.org/abs/1805.08625)).

## The idea
At the black hole where l = 2 is critical there is a static solution with l = 2. From it one can write down a function for each l ≥ 3. This function proves that l does not grow there, if two inequalities hold that contain only the static solution. An upper bound of one function is enough for them. The inequalities are then checked by interval arithmetic for all black holes, not only for the critical ones, or it is shown in another way that a black hole is not critical.

## What the theorem does not say
- It is about single modes of the linearised equations. "No growing mode" is not decay, and there is no non-linear statement.
- It does not say that l = 2 is the mode that grows fastest. It does not order l = 3 against l = 4.
- It gives no value of the critical charge.
- Round horizons only, no rotation.
- In every D ≥ 8 there are extremal black holes for which l = 3 grows as well; l = 2 grows there too.

## Programs
See [`programs/README.md`](programs/README.md). `certL.cpp` and `coverB.cpp` verify the inequalities for one dimension at a time, `allD.cpp` and `second_all/boxes.cpp` for all D ≥ 17 at once; the paper says what these two share. The other programs are checks. The workflow *Certificates* repeats everything; it needs about 55 jobs of a few minutes each.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. Artificial intelligence was used for assistance. The author takes responsibility for the content. Contact: arhan@quantavane.com

Text: CC BY 4.0 (`LICENSE`). Programs: MIT License (`LICENSE-CODE`).
