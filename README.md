# Timing variance of many acoustic flights

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions.

Read [proof.pdf](proof.pdf) or [the source](proof.md) for the question and partial results. The main open issue is the global minimum at specular probability one eighth.

## Reproduce the checks

```sh
python3 -B check.py
python3 -B audit.py
python3 -B ellipsoid.py
```

The first command uses standard Python and exact fractions. It checks the mode inequalities in Sections 8 and 9. The two printed bounds for each low degree are integers rounded outwards after multiplying the coefficient by ten to the eighteenth power. It also checks the higher-mode finite inequalities and the starting point of the increasing tail estimate. An exception means a required check did not pass.

The second command uses mpmath. It evaluates full geometric sums before numerical integration in the inward cosine. The numerical values must lie in the exact series intervals computed at order 42. It also tests the chord identity on a twelve-state model by summing 1600 covariance lags. That model checks operator algebra only.

The last command checks the three Bernstein coefficient bounds in Appendices C and D, using python-flint 0.9.0. Its inputs are exact integers and rational numbers. The ellipsoid proof also uses the mirror inequality from our [separate submission](https://github.com/DelicateNorman/triaxial-two-flight-bound/tree/21eb33b73c94b28bc621d519b9c7442c5a078139). To reproduce that calculation, use its own instructions and certificate.

Compare the combined output to [check_output.txt](check_output.txt). We used Python 3.12.3 and mpmath 1.3.0.

None of these checks certifies a general shape inequality. See Section 10 for a residual estimate that could certify a counterexample given rigorous bounds on geometry and integrals for a proposed room.

## Optional rendering

Use `python3 -B figure.py` with NumPy 2.6.0 and Matplotlib 3.11.2 to regenerate [the threshold comparison](threshold.png). It illustrates the sign changes by truncating at lag 40, independently of the strict sign tests. Use `sh rebuild.sh` with Pandoc, TeX Live, latexmk and Poppler for the PDF. Temporary files go under `build/`.

[The research record](log.md) and [timestamped technical excerpts](actions.jsonl) include early numerical approximations and their correction. In particular the provisional low-degree bracket was rejected by the exact program and replaced.
