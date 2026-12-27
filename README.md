# Optimal Finite Gabor Windows and the Additive Gap of the Hermite Construction

Abhinav Nigam · Research draft v1.0.0 · 26 December 2026 (US Eastern time)

**[Read the paper](math/hermite.pdf)** · [Lean proof guide](lean/README.md) · [Verification logs](verification/) · [Download the release](https://github.com/AbhinavNigam123/finite-gabor-windows/releases/tag/v1.0.0)

Does normalizing the Zak transform of a discrete oscillator ground state give the best localized orthonormal Gabor generator? In dimension 25, a change at one Zak site lowers the energy. The Lean proof also gives improvements arbitrarily close to the proposed window. This addresses the exact claim in [Lammers and Stampe, V.2(2)](https://doi.org/10.1109/SAMPTA.2015.7148867) under [Park's unitary convention](https://arxiv.org/pdf/2612.12331#page=2). Park's relative asymptotic result is consistent with this failure.

**Research status and AI disclosure.** This is a public working draft. Independent human review is pending. Abhinav Nigam directed the investigation and requested adversarial tests. OpenAI's GPT-6.3 Astra through Codex generated substantial portions of the proposed results and proofs, the Lean formalization, the verification programs, figures, literature searches and manuscript. Additional AI agents checked the work. This project is independent of OpenAI and does not imply institutional endorsement. A GitHub release documents public availability. Priority and the interpretation of the conjecture require separate assessment.

## Scope and evidence

The signal length is N = d², with both lattice steps equal to d and a unitary discrete Fourier transform. The energy A_d includes the factor d². Counts identify generators differing by a single common phase. Changing the lattice, the cost, or the meaning of equivalence changes the problem.

| Claim | Evidence in this archive |
|---|---|
| The proposed window fails to minimize at N = 25 | End-to-end Lean proof, an independent pencil-and-paper variation, and direct numerical evaluation |
| An explicit one-site edit lowers A₅ by more than 0.003 | Lean proof. Direct evaluation gives about 0.00460566 |
| Every positive radius contains an admissible improvement | The closed Lean theorem [no_local_minimum25](lean/Local.lean) handles distance in the original signal space |
| An eight-site symmetry-preserving edit lowers A₅ by about 0.03855101 | Paper and rational enclosures in finite_witness.py |
| The unrestricted optimum is about 10.36563453588 at N = 25 | Global comparison in the paper plus the scalar enclosure in optimal25.py. Stationarity alone would be insufficient |
| Odd sides have one minimizing class. Side 2 has a circle of classes. Each even side d ≥ 4 has exactly four | Paper, with a finite subdivision certificate for the ten even sides 4 through 22 |
| The Hermite excess tends to a positive constant between 0.06291980688 and 0.06291980691 on odd sides | Analytic argument using Park's transfer, followed by the residual bounds in gap.py |
| The minimum minus 2π log d tends to a constant near −0.1185813222 for both parities | Paper and absolute.py, which uses the gap enclosure from gap.py |
| Along odd sides, the fraction of phases that exact minimizers must change tends to one | Appendix B. The quantitative statement uses shrinking tolerances. Numerical overlap counts cannot certify exact equality |

Lean covers the dimension-25 counterexample and its local version. The other statements require review of the mathematical arguments and the connection between the arithmetic and the proofs. The fixed-dimension counterexample does not rely on those other results.

## Reproducing the evidence

**Lean.** See [lean/README.md](lean/README.md) for Lean 4.24.0, the pinned Mathlib revision and the build command. [Lake-check.txt](verification/Lake-check.txt) records the clean check. No local compiled objects are distributed.

**Mathematical calculations.** The recorded run used CPython 3.11.13, NumPy 2.3.1 and SciPy 1.16.0 on Linux x86-64. With those packages already installed, run the following in the directory containing this README.

```sh
python -I -B verify.py
```

This runs all 13 programs, stopping at the first failure. Select a group with a single argument, for example `python -I -B verify.py certificates`. The wrapper makes a temporary copy of the Python sources, enables single-threaded BLAS and leaves the archive unchanged. Assertions must be enabled. Compare [Reproduce.txt](verification/Reproduce.txt). Numerical last digits, trial fields, and the number of boxes visited can vary by machine.

* **certificates** runs geometry, finite_witness, scalar7, optimal25, verify_odd, general, even_checks, gap and even. The scalar_checks module is imported by other checks. The value R = 512 in the gap certificate is a truncation radius for an infinite-grid estimate.
* **constants** runs absolute using standard-library rational arithmetic. It assumes the displayed enclosure for the gap. Run certificates first to check that input.
* **diagnostics** runs dense, periods and overlap. The last two programs print the tables in [periods.csv](math/periods.csv) and [overlap.csv](math/overlap.csv). Here d is the side, so d = 513 means 263169 sites. Floating-point diagnostics play no role in proving exact agreement or disagreement at a given site.

**Typesetting.** From the math directory, build hermite.tex with the standard article class and the packages in the preamble. The verified build used Tectonic 0.17.0 with a populated resource cache.

```sh
tectonic --only-cached --untrusted --keep-logs hermite.tex
```

The seven TeX files contain the text, vector figures and bibliography. There is no external image or bibliography database. A rebuilt PDF may differ in creation metadata. The archived PDF has 35 US-letter pages.

**Integrity.** On a system with sha256sum, check the extracted evidence before rebuilding by running `sha256sum -c SHA256SUMS.txt`. A digest identifies file contents. It cannot establish date, originality, correctness, or authorship.
