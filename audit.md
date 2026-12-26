# Checks and limitations

## Model and prior work

The time limit in the Fano factor is taken in the finite stationary process. The rate scale cancels. The two references were read in the original versions cited in the note. Derrida, Douçot and Roche analyze the open chain and explain why current cumulants are independent of the counting bond at long times. Akkermans and coauthors discuss stationary correlations on finite graphs, diffusive universality and finite-size corrections as a broad research direction. We did not locate their posing or solving the endpoint distribution problem. A literature search cannot establish novelty conclusively. The catalog's PC-90462 concerns coherent single-particle scattering with quantum transmission noise, a different model.

## Finite and limiting arguments

- Under unit current the martingale bracket gives the noise. The two-particle operator has unordered states. Each missing collision term contributes to the source with the sign shown in Section 2. The direct generator tests differentiate the simple stationary eigenvalue using a centered corrector. They include tied potentials and contact edges.
- In the subdivision argument terminal spectator values vanish. The comparison is pointwise in the array. One can take perturbations to distinct potentials before passing to a chain. In the chain recovery construction, removing one grid interval maps adjacent pairs to a genuine diagonal.
- The limiting design measure is allowed to be singular. In particular the saturation argument takes limits at a fixed minimizing measure using the parallelogram identity. It avoids assuming continuity of all section energies. For the deformation in Section 8 it suffices to use the energy upper bound and strong convergence at almost every saturated section.
- A separate derivation of the local ODE used its power series at zero. The derivative of the hypergeometric expression and a 60-digit quadrature give E near 0.7154029071205, in agreement with direct integration. This is a diagnostic. Neither the ODE calculation nor the fitted density proves that the proposed local profile describes a rescaled limit.

## What the verifier checks

The lower bound uses the exact trace on straight diagonal elements and the maximum of row energies. The upper bound uses a stream function to represent the trace, Simpson integration of polynomials and upward rounding of square roots by integer arithmetic. No assumption of optimality of either trial matrix is used. The checker rejects altered shapes, types, symmetry, boundary data, blank trials and paired off-diagonal spikes. The code does not establish the functional identities, convergence or uniqueness, which require mathematical review.

## Triangle orientation check

In an early draft the two vertical slopes in Section 10 were interchanged. The part of width fraction t abuts the left edge and uses the slope there. The part with width fraction 1-t abuts the right edge. We corrected the formula and verifier before release. This changes the rounded upper bound from about 0.15192213 to 0.15192272. The two broad inequalities and the open question are unchanged.

The separate calculation in [simplex.py](simplex.py) solves for the gradient on each triangle from its three vertices. It integrates the square of the affine function by barycentric moments. On a triangle with nodal values z the mean square equals the sum of the squared sum and the sum of squares divided together by twelve. Both reduced rational bounds agree exactly. This cross-check uses the supplied trial only.
