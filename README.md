# Wu’s logarithmic correction for the dilute Bose gas

**[Read the 43-page manuscript (PDF)](Wu-logarithmic-correction.pdf)** · [LaTeX source](manuscript/wu.tex) · [Literature search](manuscript/LITERATURE.md) · [Reproduce the checks](manuscript/README.md#reproduce-the-checks)

This research draft presents a proposed proof of T. T. Wu’s logarithmic correction to the ground-state energy of a three-dimensional dilute Bose gas, including hard spheres. The thermodynamic limit is taken before the dilute limit.

> **Research status** — Generated with OpenAI Codex on 19 December 2026. The analytic argument awaits independent mathematical review. The [computational checks](manuscript/checks.txt) cover finite inequalities, sample identities and numerical integrals.

## Proposed result

For particle density $\rho$, scattering length $a$, gas parameter $\gamma=\rho a^3$ and one-particle kinetic energy $-\Delta$, the proposed expansion is

$$
\frac{e(\rho)}{4\pi a\rho^2}
=1+\frac{128}{15\sqrt{\pi}}\sqrt{\gamma}
+8\left(\frac{4\pi}{3}-\sqrt{3}\right)\gamma\log\gamma+O(\gamma).
$$

## Reading guide

- **Section 1.3** traces the three contributions to the logarithmic coefficient.
- **Sections 2–10** develop the proposed energy lower bound for a smooth repulsive interaction. The matching upper bound for the reference potential is due to [Brooks, Oldenburg, Saint Aubin and Schlein](https://arxiv.org/abs/2506.04153).
- **Section 11** compares interactions at fixed scattering length and takes the hard-sphere limit.
- **Appendix A** gives a shorter argument for the coefficient alone. **Appendix B** proves the finite exponent inequalities by hand.

See the [build instructions and detailed reading guide](manuscript/README.md) for the LaTeX build and four Python checks.
