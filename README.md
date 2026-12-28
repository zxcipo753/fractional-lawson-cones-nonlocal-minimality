# Stable fractional Lawson cones that do not minimize perimeter

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485) · December 28, 2026  
Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).

[Paper](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Repository](https://github.com/zxcipo753/fractional-lawson-cones-nonlocal-minimality)

## Result

For the kernel $|X-Y|^{-n-s}$, consider the stationary double cone
$E=\{(x,t)\in\mathbb R^{n-1}\times\mathbb R: |t|<\alpha_n(s)|x|\}$.
A compact competitor closes the gap between the sheets over a disk and gradually restores their original heights outside the disk. It decreases fractional perimeter for every $0<s<1$ in ambient dimensions seven and eight, even at the stability threshold in dimension seven.

| Ambient dimension | Stability off the vertex | Minimization against compact changes |
| --- | --- | --- |
| 3 through 6 | Unstable at every order | Fails at every order |
| 7 | Strictly stable below $\sigma$, zero Hardy gap at $\sigma$, unstable above it, with $0.176<\sigma<0.178$ | Fails at every order |
| 8 | Strictly stable at every order | Fails at every order |
| 9 and above | Strictly stable at every order | Undecided here |

The $(6,1)$ cone refutes the universal small-order conjecture after Theorem 2 on [page 3 of Dávila, del Pino and Wei's 2013 note](https://arxiv.org/pdf/1303.0593#page=3). The link of type $(6,1)$ has two components. The minimality results for the connected $(4,3)$ link concern a different cone. The qualitative stability results overlap the broader [classification of Gui, Qian, Wei and Zhao](https://arxiv.org/abs/2612.03721). The proof of the finite decrease is independent of the stability calculation.

## Reproduce the finite inequalities

Run the commands from the directory containing this file. Python 3.9 or newer suffices. The verifier uses the standard library and requires no external data, network connection or third-party packages.

```sh
python3 -I -B verify.py
```

A successful run prints `PASS` on its last line and exits with status zero. It checks 98 polynomial identities, the stationary angle enclosures, the signed integral bounds and the inequalities for stability and the unique transition. Every decision uses integers or rational numbers, with directed rounding where needed. Checks remain active under Python optimization.

Two optional runs isolate the short argument and test a second partition.

```sh
python3 -I -B verify.py --small-order
python3 -I -B verify.py --refine
```

The first command checks the polynomial identities and just the seven-dimensional comparison on $0<s\le 1/32$. Sections 2–5 with this interval already suffice for the counterexample. The second repeats the full checks with 32 height panels instead of 16. It replaces each radial grid parameter $G$ by $G+\lfloor G/3\rfloor+23$ and changes the terminal cell. The two partitions share the arithmetic routines.

### Expected comparison bounds

Both columns on the right are upper bounds rounded up. For each order interval starting at $s_0$, Section 4.3 bounds the bracket in (11), including the positive $1/200$ term, by a step function $f$. The measure is $d\pi=(1-s_0)(q/(1-q))^{s_0}dq$. The columns give the largest bound on the full integral and on any integral from a grid point $a<1$ to 1, respectively. The program prints these numbers in billionths.

| Run | Dimension | Order intervals | Radial cells | Full integral | Right intervals |
| --- | ---: | ---: | ---: | ---: | ---: |
| Default | 7 | 13 | 3,229 | −0.105173336 | −0.000895373 |
| Default | 8 | 24 | 18,892 | −0.021195447 | −0.000038453 |
| Refined | 7 | 13 | 4,559 | −0.169958778 | −0.001382548 |
| Refined | 8 | 24 | 25,649 | −0.046750326 | −0.000066468 |

The normalized Hardy gap in dimension seven lies in $[0.001211,0.001704]$ at $s=0.176$ and $[-0.001645,-0.001150]$ at $s=0.178$. The upper bound $-0.149480$ concerns $2\Phi_s/X_1$ **at fixed angle** in (22). Section 9.1 controls the moving angle. The lower bound for the normalized eight-dimensional gap is $0.869789$. The program prints these stability quantities in millionths.

### What the program checks

| Paper | Routines | Finite checks |
| --- | --- | --- |
| Section 2, (3)–(5) | `interval_ap`, `bound_b` | Moment and coefficient enclosures, tail inequalities, signs at trial latitudes |
| Section 3, (7) | `radial_replay` | Two evaluations for monomial second derivatives of degrees 0 through 6 at 14 parameter choices |
| Section 4, (8)–(13) | `hyper`, `kernel`, `partitions`, `qbound`, `close_q`, `perimeter_slab` | Kernel and panel bounds, coverage in order, all right intervals of each grid |
| Sections 7–9, (18)–(22) | `rlist`, `wlist`, `outer_dimensions`, `stable8`, `derivative7`, `bracket` | Coefficient bounds, signs by dimension, derivative and endpoint enclosures |

The proof establishes the variation formulas, convergence, infinite-tail reductions, extension from grid bounds to every order, compact truncation, isotopy, cylinder comparison and sharpness of the Hardy inequality. The polynomial tests are consistency checks. The derivation of (7) for the fractional kernel is analytic.

## Integrity and typesetting

Check the six other files against the manifest before rebuilding the paper. The build commands write a fresh PDF in a separate directory. The diagram is drawn in LaTeX and the bibliography is included in the source.

```sh
shasum -a 256 -c SHA256SUMS.txt
mkdir -p build
tectonic --outdir build main.tex
```

The supplied PDF was compiled with Tectonic 0.17.0. A first build may download TeX packages. The PDF creation timestamp can change on recompilation.

## Citation

Peiwei Wu and Qian Peng (2026). *Stable fractional Lawson cones that do not minimize perimeter*. [Repository](https://github.com/zxcipo753/fractional-lawson-cones-nonlocal-minimality).

[CITATION.cff](CITATION.cff) gives the machine-readable citation for the release. [.zenodo.json](.zenodo.json) describes the preprint.
