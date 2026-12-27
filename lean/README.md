# Formal counterexample in dimension 25

**Tested environment**  Lean 4.24.0 for Linux x86-64 and Mathlib v4.24.0, commit f897ebcf72cd16f89ab4577d0c826cd14afaafc7. The manifest records the transitive package commits. The project includes only proof sources, configuration and the check script. The compiler and the library are separate dependencies.

## Reproduce

Use a clean copy of this directory. With the pinned Lean toolchain installed, obtain the dependencies specified by the supplied Lake manifest using the standard Mathlib workflow. For an already prepared Mathlib environment the verification itself requires no network access.

```sh
lake exe cache get
lake env bash check.sh
```

Alternatively, from a clean copy with the pinned, compiled Mathlib on LEAN_PATH, run `bash check.sh`. The script invokes Lean on every local source in dependency order. Compile in a clean directory that contains no stale local object files. The verification log was produced with `lake env bash check.sh` in a clean build of the local modules. The local build used a verified leantar 0.1.16 binary for cache extraction and omitted the optional ProofWidgets frontend download. Those are preparation details only. The proof imports the pinned mathematical library. No change was made to a mathematical dependency to establish the result.

## What to inspect

1. Read the statements of `Gabor.counterexample25` and `Gabor.not_exactOptimality25` at the end of [Counterexample.lean](Counterexample.lean). Both are closed, with no mathematical hypotheses. The first supplies a ground energy, its lower bound over all complex signals, existence of a positive normalized ground vector, and the conclusion for every such vector. The second explicitly negates the proposition that any such choice attains the least cost among orthonormal Gabor generators.
2. Audit `F` in Fourier, `cost` in Split, `atom25` and `Admissible25` in Coordinates, and `Basis25`, `zak25`, `positiveUnit`, `proposed` and `exactOptimality25` in Counterexample. Both orthogonality and spanning are included. The Gram calculation uses the complex inner product. The synthesis procedure is tied back to the normalized short transform by an identity in the final theorem.
3. Base and Trig fix the coefficients. GroundState uses a continuous shooting argument and a rational interval certificate. Minimal proves the ground-state representation and rigidity. Fourier, Split, Transform, Coordinates and Completeness supply the full cyclic transform, Gram and basis bridges. Bounds and Cells certify the finite array. Descent proves the exact energy change.
4. The scaled difference is strictly greater than 3/1000. The factor 25 converts from the unscaled sum of the two squared difference norms. The formal edit multiplies the phase at (1,2) by (9999+200i)/10001. It does not preserve all symmetries required by the separate real Fourier-fixed construction.

5. Read [Local.lean](Local.lean). The theorem `Gabor.no_local_minimum25` constructs, for every positive radius ε, a generator whose ordinary signal distance is positive and less than ε. The decrease in the scaled objective exceeds (3/20) min(ε,1/50). The proof computes the exact distance using Parseval. This strengthens the fixed comparison to failure of local optimality. No topology on the phase chart is assumed.

The final axiom reports must contain only `propext`, `Classical.choice` and `Quot.sound`. No proof holes, custom axioms, native evaluation oracle or external numerical certificate are used in the Lean theorem. Inspect the correspondence to the literature separately. Lean cannot certify priority, a reader's interpretation of a published conjecture, human authorship or correctness of the axiomatic foundations themselves.

## Scope

The theorem addresses the exact minimization assertion in the unitary convention of [Park, Sections 1 and 2](https://arxiv.org/pdf/2612.12331#page=2). The formal Zak transform is square root of five times Park's transform at (−n,m). The positive Fourier convention, order of shifts and energy are specified explicitly. The growth statement and the relative limit are unaffected. None of the all-side claims, the identification of the exact optimizer at dimension 25, the limiting constants or the support theorem have been formalized in this project.
