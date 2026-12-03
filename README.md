# two-trajectory-prbg

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24768923.svg)](https://doi.org/10.5281/zenodo.24768923)

Reference implementation and experiments of the article

> J. R. Pulido-Luna, R. Rivera-Rodríguez, and J. L. Echenausía-Monroy,
> "A Pseudorandom Bit Generator Based on the Divergence Between Two
> Trajectories of a Fractional-Order Chaotic System," submitted to
> *IEEE Access*.

## 1. Identification

**Authors**

| Name | ORCID | Affiliation |
|---|---|---|
| Jesus Rogelio Pulido-Luna | [0000-0002-5141-9915](https://orcid.org/0000-0002-5141-9915) | 1, 2 |
| Raúl Rivera-Rodríguez | [0000-0002-1968-8525](https://orcid.org/0000-0002-1968-8525) | 1 |
| Jose Luis Echenausía-Monroy | [0000-0001-5314-3935](https://orcid.org/0000-0001-5314-3935) | 1 |

1. Departamento de Electrónica y Telecomunicaciones, División de Física
   Aplicada, CICESE, Ensenada, B.C. 22860, México.
2. Dirección de Posgrado e Investigación, Universidad Tecnológica de
   Tijuana, Tijuana, B.C. 22253, México.

**Summary.** The generator integrates two trajectories of the
fractional-order Chua system, in the Caputo sense, from initial
conditions placed symmetrically about a centre. At each step it reads the
weighted Chebyshev distance between them, normalized by the extents of
the attractor so that it lies in [0, 1], and quantizes it into one byte.
The key is the centre of the pair, the perturbation that separates the
two trajectories, and the derivative order. The generator is compared
with a reference that reads one normalized coordinate of a single
trajectory over the same samples.

**Role of the code.** The code implements both generators and produces
every figure and every numerical result of the article: the extents of
the attractor, the key-sensitivity analysis, the statistical batteries
(NIST SP 800-22, TestU01 and ENT), the quantization-scale sweep and the
cost per bit.

## 2. Dependencies and requirements

**Julia.** Version 1.13.3. The packages and their exact versions are
fixed by `Project.toml` and `Manifest.toml`: CairoMakie 0.15.15,
LaTeXStrings 1.4.1, MathTeXEngine 0.6.9 and StaticArrays 1.9.22, together
with the standard libraries LinearAlgebra, Printf, Random and Statistics.

**External test suites**, needed only by scripts 08, 10, 11 and 15:

| Suite | Source | Used by |
|---|---|---|
| NIST SP 800-22 | The `arcetri/sts` build, https://github.com/arcetri/sts | `08_nist.sh` |
| ENT | https://www.fourmilab.ch/random/ (packaged as `ent` in several Linux distributions) | `10_ent.sh` |
| TestU01 | http://simul.iro.umontreal.ca/testu01/tu01.html (packaged in several Linux distributions) | `11_testu01.sh`, `15_scale_testu01.sh` |

The TestU01 driver, `11_testu01.c`, is compiled by the scripts that use
it and needs a C compiler. The shell scripts need `bash`.

**System.** The results of the article were obtained on Linux
(x86_64) with an AMD Ryzen AI 9 HX 370 processor.

**Disk space.** About 250 MB for the two sequences of 10^9 bits, and
about 225 MB for the streams of the quantization-scale sweep.

## 3. Installation

```bash
git clone https://github.com/rogelioxpulido/two-trajectory-prbg.git
cd two-trajectory-prbg
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

The last command installs the Julia packages at the versions of
`Manifest.toml`. The first installation, including the precompilation
of CairoMakie, takes minutes.

The test suites of Section 2 are installed separately, following their
own instructions. If `sts` is not on the `PATH`, its location is passed as
`STS=/path/to/sts`. If TestU01 was built from source, its location is
passed as
`CFLAGS="-I$HOME/testu01/include" LDFLAGS="-L$HOME/testu01/lib"`.

## 4. Reproduction of the experiments

The scripts are numbered in the order in which they must be run, since
each one reads what the previous ones wrote. All of them are run from the
root of the repository. Every output is written to `results/`, which the
scripts create.

```bash
julia --project=. -t auto scripts/01_extents.jl
```

The option `-t auto` lets the scripts that integrate several independent
trajectories spread them over the available threads. The arithmetic of
each trajectory does not depend on the number of threads.

| Script | Produces | In the article | Time |
|---|---|---|---|
| `01_extents.jl` | Extents of the attractor, `results/extents.txt` | Eq. (17) | minutes |
| `02_chua_characteristic.jl` | `pulid1.eps` | Fig. 1 | seconds |
| `03_phase_portraits.jl` | `pulid2.eps` | Fig. 2 | seconds |
| `04_lyapunov_bifurcation.jl` | `pulid3.eps` | Fig. 3 | minutes |
| `05_sequences.jl` | The two sequences of 10^9 bits | Section IV | minutes |
| `06_neighbouring_keys.jl` | Correlations of unrelated and neighbouring keys | Section IV-C | minutes |
| `07_correlation_figure.jl` | `pulid4.eps` | Fig. 4 | seconds |
| `08_nist.sh` | NIST SP 800-22 reports | Section IV-D | minutes |
| `09_nist_table.jl` | `nist_table.tex` | Appendix | seconds |
| `10_ent.sh` | ENT reports | Table 2 | minutes |
| `11_testu01.sh` | TestU01 reports | Table 2, Appendix | minutes |
| `12_cost.jl` | Cost per bit, `cost.txt` | Section IV-F | minutes |
| `13_criteria.jl` | Summary of the criteria, `criteria.txt` | Table 1 | seconds |
| `14_scale_streams.jl` | Streams of 10^8 bits at each scale | Section IV-E | minutes |
| `15_scale_testu01.sh` | TestU01 reports at each scale | Section IV-E | minutes |
| `16_scale_breakdown.jl` | `pulid5.eps`, `breakdown.txt` | Fig. 5 | seconds |

Script `05_sequences.jl` takes two optional arguments, the total time of
the run and the number of bytes to write, zero meaning all of them:

```bash
julia --project=. -t auto scripts/05_sequences.jl            # 10^9 bits per generator
julia --project=. -t auto scripts/05_sequences.jl 600 0      # a short run
```

## 5. Other notes

**Reproducibility of the bits.** The bits are read from the last digits
of a computed orbit, so they are reproduced exactly only under the same
arithmetic: IEEE 754 double precision and the same order of summation in
the convolution of the Grünwald–Letnikov scheme. The statistics,
correlations and figures do not depend on these details.

**Parameters.** Every constant of the study (system parameters, key,
step size, memory length, discard rule and quantization scale) is defined
once in `src/parameters.jl`.

**Figures.** The figure files are named `pulid1.eps` to `pulid5.eps`, as
required by IEEE Access.

**License.** MIT, see `LICENSE`.
**Citation.** See `CITATION.cff`. The version used in the article,
1.0.0, is archived on Zenodo as
[10.5281/zenodo.24768924](https://doi.org/10.5281/zenodo.24768924), and
all versions as
[10.5281/zenodo.24768923](https://doi.org/10.5281/zenodo.24768923).
