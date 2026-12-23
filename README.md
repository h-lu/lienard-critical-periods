# Sharp bounds for critical periods of classical Liénard centers

**Haibo Lu · Shanghai Institute of Technology · December 23, 2026**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25554638.svg)](https://doi.org/10.5281/zenodo.25554638) · [Zenodo record](https://zenodo.org/records/25554638)

[Read the 53-page paper (PDF)](Lienard-critical-periods-53p.pdf) · [Download the reproducibility archive](lienard-g3-r1.zip) · [Reproduction guide](lienard-g3-r1/CHECKS.md)

## Research question

How many critical periods can a classical reversible Liénard center have over its **entire maximal open period annulus**? We study the physical period of periodic orbits for

```math
\dot x=y-G(x),\qquad \dot y=-\varepsilon x,\qquad
G(x)=F(x^2/2),\quad \varepsilon>0,
```

where $G$ is an even real polynomial of degree $2N$, $G(0)=0$. A critical period is a zero of the derivative of the least period with respect to amplitude; zeros are counted with multiplicity.

## Main results

| Setting | Sharp conclusion |
|---|---|
| Quartic $G=a_2x^2+a_4x^4$, all $\varepsilon>0$ | Exactly two simple critical periods if $a_2a_4<0$; otherwise the period function is strictly increasing. |
| Sextic $G=a_2x^2+a_4x^4+a_6x^6$, all $\varepsilon>0$ | At most four critical periods, counting multiplicity; four is attained. The normalized parameter plane has a classification organized by two analytic double-zero curves. |
| Arbitrary fixed even polynomial $G$, sufficiently small positive $\varepsilon$ | At most $2m\le 2N-2$, where $m$ is the number of distinct positive roots of odd multiplicity of $F'$. The bound $2N-2$ is sharp and the theorem also covers coinciding critical values. |

In the fixed-profile, no-tie case, the exact count is twice the number of strict record extrema. The small-parameter threshold depends on the polynomial, and the result is uniform on compact families with the stated fixed root-multiplicity data.

## Proof approach

* Use the amplitude coordinate $u=x^2/2$ and retain the physical time weight of the two velocity branches.
* Derive variation and integral identities for the period derivative and study the direction of zero crossings.
* In degree six, normalize the two positive roots of $F'$, vary the integration endpoint and separate the parameter regimes. The finite inequalities remaining after the analytic reductions are certified with interval arithmetic in two rounding modes.
* For general degree, the proof uses analytic entrance, turning-point and endpoint estimates in the small-parameter regime.

The global quartic and sextic results are computer-assisted mathematical proofs; the arbitrary-degree small-parameter result is analytic. The manuscript distinguishes these methods from formal proof-assistant verification.

## Reading guide

Start with Theorems 1.1–1.3 on pp. 1–2. Section 2 explains the common physical-time identity. Sections 5–10 contain the sextic reductions and certificate validation, and Theorem 11.1 gives the precise sextic bifurcation classification.

## Reproducibility

The archive includes the complete LaTeX source, original certificate data, the mathematical checkers and instructions to replay the interval computations.

```sh
sha256sum -c SHA256SUMS
unzip lienard-g3-r1.zip
cd lienard-g3-r1
sha256sum --strict --quiet -c MANIFEST.sha256
bash reproduce.sh full
bash build.sh
```

Read [CHECKS.md](lienard-g3-r1/CHECKS.md) for toolchain requirements and independently selectable checks. The published PDF is the 53-page standard-disclosure revision, with mathematical content and numerical certificate inputs unchanged.

**Keywords:** Liénard systems, critical periods, period function, reversible centers, bifurcation theory, sharp bounds, singular perturbation, slow–fast systems, interval arithmetic, computer-assisted proof.

**Citation:** Haibo Lu, *Sharp bounds for critical periods of classical Liénard centers*, preprint, December 2026.

The manuscript is shared under CC BY 4.0.
