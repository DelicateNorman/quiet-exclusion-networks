# Development notes

- Started with the origin of the one-third current noise and the dependence of its finite correction on edge rates and topology.
- Used a harmonic correction to the counted current. The correlation part of its variance reduces to a two-particle Dirichlet problem.
- Subdividing a long edge through an existing site leaves a square after including the three special spectator terms. This reduced the optimization over graphs to a mesh design.
- Took a continuum limit through a compressed triangular grid. Used heat smoothing to approach singular designs by smooth positive ones. Derived a positive kernel by diagonalizing the weak equilibrium equation, then recovered uniqueness by the one-dimensional Green kernel.
- A simultaneous coordinate deformation gave an identity for the averaged energy in a cross section. Testing with the optimizer times a local weight gave two-sided bounds for the endpoint mass.
- The homogeneous half-line ansatz yielded a numerical prediction checked by an ODE solver and a separate hypergeometric calculation. Its applicability near the endpoint remains unresolved.
- Tested trial weights first by direct optimization and then by iteratively equalizing the section energies. Converted the resulting arrays to integer units for a reproducible enclosure. Performed small-network and invalid-input tests.

- Checked the two triangle orientations by affine interpolation, corrected the vertical slopes and cross-checked the revised strip bounds by barycentric moments.

OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, verification and writing. [Twenty timestamped technical excerpts](actions.jsonl) include intermediate versions. The final files supersede the drafts. Unrelated work is omitted.
