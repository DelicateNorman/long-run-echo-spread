# Research record

30 December 2026 UTC. OpenAI Codex (gpt-6.3-astra high) assisted with the calculations, manuscript and checks. The selected technical excerpts contain exploratory and superseded versions. They omit unrelated actions and local identifiers.

* 01:38–01:40. Compared the proposed many-flight question with earlier work on pairs. Tested the spherical coefficient by quadrature and separated the effect of runs from that of wall memory.
* 01:40–01:42. Checked the papers on room acoustics and stochastic billiards. Explored tail estimates and trigonometric integrals for bounding all sufficiently high harmonics.
* 01:42–01:44. Implemented the exact rational calculation. The trial lower endpoint 0.169360100744 gave a strictly negative coefficient. Moved the interval down by one unit in the final decimal place and checked both signs and every remaining finite inequality. Read the submission form.
* 01:45–01:47. Developed the reduction on chords, the expansion by specular runs, the regularity argument for taking a second variation and the all-mode sign comparison.
* 01:47–01:49. Used a separate calculation with full geometric sums inside high precision integrals and a finite Markov model. Checked the cited two-flight submission and wrote the residual bound and the scope of the comparison.
* 01:49–01:53. Checked the layout, produced the degree-two comparison and repeated the checks in a fresh directory. The combined numerical output, plot and extracted PDF text matched.

The computation certifies mode signs for the second variation. The finite model is a diagnostic. Neither settles global optimality at one eighth.

## Ellipsoid extension

* 01:54–01:55. Combined the length trial with a mirror invariant. Used spherical integration by parts to obtain a sum of products of positive angular integrals, and checked a fixed trial with weight one third on the invariant. Reduced the sum by Cauchy, Jensen and a tangent to a cubic. This left a condition involving single-direction moments.
* 01:55–01:57. Tested binomial truncations of the moment integrals. At order 15 the proposed lower polynomial divided by the squared contrast was negative at the corner with both parameters one. Order 20 passed the full Bernstein test. A separate local calculation with a different reduction, using the bound $2U_0/D\ge37/40$ on the inner square, served as an independent check. Only the direct order 20 calculation is used in the appendix.
* 01:57–01:59. Wrote the exact checker and the proof, verified the angular identities and reviewed the additional pages. All nine altered polynomials and both shorter truncations were rejected.
* 01:59–02:01. Rechecked the submission form and the cited ellipsoid submission. For a numerical check of the scalar bounds, changed decimal input strings to exact ratios accepted by the rational constructor. The three angular identities agreed within $10^{-13}$ in five examples including both spheroidal ends of the outer edge. Repeated the checks and PDF build on a fresh copy and compared the results.

The appendix relies on the separately submitted mirror estimate for ellipsoids. The proof for arbitrary rooms remains open.
