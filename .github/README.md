# Optimal Gabor windows and the failure of the finite Balian–Low minimization conjecture

**Abhinav Nigam** · [Hexagon preprint and version history](https://hexagonmath.org/2612.11557) · [Original manuscript (PDF)](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/math/hermite.pdf) · [Lean proof in dimension 25](https://github.com/AbhinavNigam123/hermite-gabor-25-lean)

The projected Hermite window fails to minimize time–frequency difference energy for **every odd $d \ge 5$ in dimension $N=d^2$**. There are better orthonormal Gabor generators arbitrarily close to it, even among real, Fourier-invariant windows with the same value at sample zero. This disproves the exact minimization claim in [Bowman's formulation of the finite Balian–Low conjecture](https://dl.uncw.edu/etd/2016-2/bowmank/kylebowman.pdf#page=37).

## What minimizes the energy?

On the square lattice with both steps equal to $d$, the minimizing window is unique up to a constant phase. The preprint characterizes it through a strictly convex problem for the phase differences of the Zak transform and gives sharp bounds on how far a near-minimizer can be from the minimizing orbit.

[Park](https://arxiv.org/abs/2612.12331v1) proved that the ratio of the Hermite energy to the minimum tends to one. The revised manuscript shows that multiplying the excess difference energy by $N$ gives a quantity that converges to a positive constant between **0.06291980688 and 0.06291980691**.

## Manuscripts and release history

- **27 December 2026, 03:30:01 UTC** (26 December US Eastern). I released [*Optimal finite Gabor windows and the additive gap of the Hermite construction*](https://github.com/AbhinavNigam123/finite-gabor-windows/releases/tag/v1.0.0). The [original theorem](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/math/hermite.tex#L88-L90) states nonstationarity for every odd $d \ge 5$. The manuscript also presented a [classification of minimizers](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/math/hermite.tex#L345) and a [proposed limiting gap](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/math/hermite.tex#L529). Public access was interrupted shortly after release and restored on 29 December. The [tagged files](https://github.com/AbhinavNigam123/finite-gabor-windows/tree/v1.0.0) are unchanged.
- **29 December 2026, 01:15:38 UTC.** [Kangsu Kim's release](https://github.com/karma012382/finite-hermite-gabor-noncritical-lean4/releases/tag/v1.0.0) gives a different proof of noncriticality and quantitative bounds. The radius comparison in Section 5 of my revised paper uses [Kim's phase estimates and finite table](https://doi.org/10.5281/zenodo.25776963).
- **29 December 2026, 20:47 UTC.** [Hexagon v1](https://hexagonmath.org/2612.11557v1) develops the sharp stability estimates and shows that, at every positive rescaled radius, the greatest available energy reduction is smallest in dimension 25 alone.
- **31 December 2026, 00:16 UTC.** I submitted [the second version to Hexagon](https://hexagonmath.org/2612.11557) under the title above. It reconstructs the proof and numerical enclosure of the limiting gap, treats near equality in the stability bound and compares the energy of Kim's window with the exact minimum in dimension 25.

## What Lean verifies

The original release verifies a [one-site improvement](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/lean/Counterexample.lean#L122-L131) and [failure of local minimality](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/lean/Local.lean#L106-L113) in dimension 25. The later [eight-site Lean proof](https://github.com/AbhinavNigam123/hermite-gabor-25-lean) verifies the symmetry-preserving descent and quantitative bounds in Theorem 1.1. The classification, stability theory and limiting gap rest on the written arguments.

[Reproduce the original calculations](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/README.md) · [Original Lean guide](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/lean/README.md) · [Eight-site proof archive on Zenodo](https://doi.org/10.5281/zenodo.25808635)

## Additional attribution

The graph lemma in “A Reduction by Cuts” also follows from [Garroni, Petrache and Spadaro, Theorem 4.2](https://arxiv.org/pdf/2408.02136#page=16), by adjoining a single boundary vertex that receives the prescribed mass from each original vertex. The original draft omitted this reference.

## Research methods

I directed the research and set verification goals. I used OpenAI Codex throughout, with GPT-6.3 Astra for the original manuscript. AI systems developed the counterexample and theorems, constructed and critiqued proofs, wrote and ran code, produced the Lean formalizations, searched the literature and drafted and revised the manuscript. Independent human review remains pending.
