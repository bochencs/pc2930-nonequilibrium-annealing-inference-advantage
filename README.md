# PC-2930: Provable Inference Advantage from Nonequilibrium Quantum Annealing Samples

This repository contains a complete, self-contained resolution of OpenRSI Physics Commons problem **PC-2930** (*Utility of nonequilibrium quantum annealing samples for learning and inference*), establishing sufficient conditions for a provable query and sample-complexity advantage on a spin-inference task.

## Main Theorem

On $N = 2^n$ bit strings, consider a promised family of classical spin Hamiltonians whose $n$ low-energy configurations consist of isolated vertices and adjacent dimers along a hidden spin coordinate, with fixed energy-level multiplicities and varying dimer fraction $\theta \in [1/4, 3/4]$.

1. **Equilibrium inference target:** The Bayes mean squared loss $R_*$ for predicting the hidden spin under the target equilibrium distribution satisfies $Z R_* / N = 1 + \theta + O(n/N)$ (with public partition factor $Z/N$), so relative-accuracy estimation of $R_*$ reduces to estimating $\theta$.
2. **Nonequilibrium resonant-pause readout:** A coherent, bounded-norm transverse-field sweep holding a resonant pause of duration $\Theta(\sqrt{N/n})$ suppresses adjacent dimers relative to isolated vertices of identical energy, producing a full bit-string output distribution uniformly separated from every classical temperature mixture (and with an added public deep well, separating even the single-level hit probability $\sin^2\sqrt{1-\theta} + O(n^{-1/2})$).
3. **Provable advantage in a common access model:** At fixed relative accuracy $\varepsilon > 0$ and confidence $1 - \delta$, the nonequilibrium annealer uses $O(1)$ readouts and $O((N/n)^{3/4})$ coherent energy queries (including Hamiltonian simulation and final energy checks), whereas every adaptive randomized classical point-query algorithm requires $\Omega(N/n)$ queries. In the deep-well variant, even augmenting classical algorithms with unit-cost exact unconditional Gibbs draws at arbitrary temperatures still leaves a classical lower bound of $\Omega(N^{7/8}/n)$ (and in a sample-only model without extra point tests, $\Omega(\sqrt{n})$ equilibrium draws are required).

*(Scope note: The result establishes sufficient conditions in a shared coherent energy-access query model for high-order Hamiltonians with an accurately calibrated pause; it does not claim a hardware timing guarantee or generic pairwise-device advantage.)*

## Verification

```sh
python3 -I -B verify_pc2930.py
sh check_lean.sh
```
