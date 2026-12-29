# Optimal Finite Gabor Windows and the Additive Gap of the Hermite Construction

**Abhinav Nigam** · Historical working draft v1.0.0 · **Scope and attribution update, 29 December 2026**

[Read the original paper (PDF)](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/math/hermite.pdf) · [Lean proof guide](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/lean/README.md) · [Reproduction instructions](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/README.md) · [Download v1.0.0](https://github.com/AbhinavNigam123/finite-gabor-windows/releases/tag/v1.0.0)

## What the proof establishes

In dimension 25, changing one phase of the Zak transform gives an orthonormal Gabor generator with lower difference energy than the proposed Hermite window. Such improvements exist arbitrarily close to that window. This rules out local minimality in the [unitary convention used by Park](https://arxiv.org/abs/2612.12331) and is consistent with his relative asymptotic optimality theorem.

The original Lean project covers the [one-site counterexample](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/lean/Counterexample.lean#L122-L131) and [failure of local minimality](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/lean/Local.lean#L106-L113). The paper gives a separate eight-site argument that keeps the window real and fixed by the Fourier transform. The global classification of minimizers and the proposed limit of the additive energy gap rely on mathematical arguments and computations outside that formalization. **Independent human review is pending.**

## Release history and related work

- **27 December 2026, 03:30:01 UTC** (26 December in US Eastern time). The [original GitHub release](https://github.com/AbhinavNigam123/finite-gabor-windows/releases/tag/v1.0.0) was briefly public, then made private. Its [tagged files](https://github.com/AbhinavNigam123/finite-gabor-windows/tree/v1.0.0) and release downloads remain unchanged.
- **29 December 2026, 01:15:38 UTC.** [Kangsu Kim’s v1.0.0](https://github.com/karma012382/finite-hermite-gabor-noncritical-lean4/releases/tag/v1.0.0) reports noncriticality for every odd side length from five onward, including dimension 25, and quantitative lower bounds on the energy gap. His [archived paper and code](https://doi.org/10.5281/zenodo.25734991) distinguish the explicit range in the written proof from the Lean results for sufficiently large odd sides.

This notice accompanies the restoration of public access on 29 December 2026. The timestamps document the two GitHub releases and do not establish who first discovered the results. Later revisions have their own dates.

## Additional attribution

The graph lemma in “A Reduction by Cuts” also follows from [Garroni, Petrache and Spadaro, Theorem 4.2](https://arxiv.org/pdf/2408.02136#page=16), by adjoining a single boundary vertex that receives the prescribed mass from each original vertex. The original draft omitted this reference.

## Research methods

Abhinav Nigam directed the investigation. OpenAI’s GPT-6.3 Astra through Codex generated substantial parts of the mathematics, proofs, Lean formalization, verification code, figures, literature searches and manuscript. AI tools also assisted with internal checks and this notice. The [original draft](https://github.com/AbhinavNigam123/finite-gabor-windows/blob/v1.0.0/math/hermite.pdf) includes the full disclosure.
