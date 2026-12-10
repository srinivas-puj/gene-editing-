# Microbial DNA Storage Simulator

Can a file stored in the DNA of a living microbial population still be read
back after thousands of generations of mutation, selection and genetic drift?

This project implements the model from the report **"Assessing Digital Data
Storage in Microbial Genomes Through Statistical Simulation"**, reproduces its
tables and figures with seeded, independent runs, and extends it with the
items the report lists as future work. A local web dashboard shows the
results.

![Overview](docs/overview.png)

## Quick start

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

python -m dnastore serve          # open http://127.0.0.1:8000
```

The repository includes precomputed results (`results/reproduction.json`), so
the dashboard works straight away. To regenerate them (about a minute on a
multi-core machine):

```bash
python -m dnastore reproduce             # 200 runs per configuration
python -m dnastore reproduce --runs 50   # faster, noisier
```

Store your own file in a simulated population and read it back:

```bash
python -m dnastore archive notes.txt --copies 2 --u 1e-5 --parity 8
```

The only runtime dependency is NumPy. The web server uses the Python standard
library, and the dashboard is plain HTML, CSS and JavaScript with no build
step and no external requests.

## The model

| Stage | What happens |
|---|---|
| **Encode** | Bytes are split into 20-byte blocks. Each becomes a 100-nt fragment: a 12-nt index, an 80-nt payload (160 bits, 2 bits per base) and an 8-nt CRC-16. A 4,000-byte file gives 200 fragments. |
| **Store** | Each fragment is inserted `R` = 1–4 times. Nominal density is 1.6/R bits per inserted base. |
| **Evolve** | Wright–Fisher population of `P` = 1,000 cells. Per generation each fragment copy is damaged with probability `q = 1 − (1 − u)^L`. Selection `p_sel = p(1+s)/(1+sp)`, then mutation `p_next = p_sel + (1 − p_sel)q`, then drift `x ~ Binomial(P, p_next)`. |
| **Sequence** | `Poisson(C)` reads per copy. Each read comes from a damaged cell with probability `p` and is error-free with probability `(1 − e)^L`, `e` = 0.005. |
| **Decode** | A copy is recovered when error-free intact reads outnumber error-free damaged reads (a tie is an erasure). A fragment is recovered when any copy is. |

Metrics are mean recovery accuracy (the fraction of fragments recovered),
full-file recovery probability (all fragments recovered), and the first
checkpoint at which mean accuracy falls below 99%.

## Reproduction

The report says its numbers come from a seeded NumPy implementation whose
code, seeds and trial outputs were not supplied, so they were "not newly
generated or independently verified". This project re-implements the model
from the report's equations and compares the results:

| Result | Report | This project (200 runs) |
|---|---|---|
| u = 10⁻⁶, R = 1, gen 3,000 | 0.767 | 0.768 [0.764, 0.773] |
| u = 10⁻⁶, R = 4, gen 3,000 | 0.997 | 0.997 [0.997, 0.998] |
| u = 10⁻⁶, s = 0.01, R = 4, gen 3,000 | 0.022 | 0.022 [0.021, 0.024] |
| u = 10⁻⁵, R = 1, gen 1,500 | 0.176 | 0.178 [0.174, 0.182] |
| C = 5, R = 1, gen 300 (Table IV) | 0.833 | 0.834 [0.831, 0.838] |
| Full file, u = 10⁻⁷, R = 2, gen 3,000 | 0.90 | 0.87 [0.82, 0.91] |

25 of the 26 reported values fall inside the reproduction's 95% interval. The
one outside is 0.006 against 0.005 [0.004, 0.006], a difference at the
report's rounding precision. In Table V, 22 of the 24 first-crossing
checkpoints match exactly. The other two are each one checkpoint (150
generations) away, which is expected where mean accuracy sits right at 0.99.
The full comparison is on the dashboard's **Reproduction** tab and is printed
by `python -m dnastore reproduce`.

## Extensions beyond the report

Each of these comes from the report's *Limitations* and *Future Work*
sections:

- **A decoder that uses its CRC.** The report's rule needs intact reads to
  outnumber damaged ones. If reads that fail the CRC are thrown away first,
  a single intact error-free read is enough. At u = 10⁻⁶ with one copy,
  accuracy at generation 3,000 rises from 0.768 to 0.870 at no density cost.
- **Outer Reed–Solomon code.** A systematic Cauchy RS code over GF(256) adds
  parity fragments so that any 200 of 255 rebuild the file. At u = 10⁻⁶,
  generation 3,000: two plain copies (0.8 bits/base) never give a complete
  file, two copies with RS(255,200) (0.63 bits/base) always do, and one copy
  with RS and the CRC decoder (1.25 bits/base) always does too.
- **Linked failures.** Damage shared by every copy of a fragment (a large
  deletion, recombination between repeats), which independent-copy models
  leave out. At 20% of the per-copy rate, four copies drop from 0.997 to 0.950
  at generation 3,000.
- **Sequence-level archive.** Real bytes are encoded, each copy's damaged state
  is a concrete substitution or indel, reads carry real per-base errors, and
  the decoder works on raw reads pooled by index. It also counts *silent*
  errors, where a wrong block passes the CRC.
- **Sequence constraints.** Payloads are whitened with an index-seeded
  keystream and the index is XORed with a fixed `ACGT…` mask, so structured
  data no longer produces long runs of one base. A file of zeros goes from
  runs of 80+ to under 15, at no density cost.
- **Uncertainty.** Every curve carries a 95% interval: normal approximation for
  mean accuracy, Wilson score for full-file probability.

## Dashboard

| Tab | Contents |
|---|---|
| Overview | The question, the pipeline, the key result |
| Encoder | Type text and see the fragments, with index, payload and CRC highlighted |
| Reproduction | Figures 1 and 2 redrawn with the reported points overlaid; reported vs reproduced tables |
| Simulator | Set u, s, P, C, linked damage, RS parity and the decoder, then run it live |
| Living archive | Store a message, evolve the population, and watch blocks go missing |
| Extensions | CRC decoder, outer code, linked failures, density cost |

Charts have hover tooltips and a data-table view, and work in light and dark
mode.

![Reproduction of Figures 1 and 2](docs/reproduction.png)

![Living archive: a message decaying over 3,000 generations](docs/archive.png)

## Project layout

```
dnastore/
  codec.py        bytes <-> fragments, CRC-16, whitening, density
  rs.py           Reed-Solomon erasure code over GF(256)
  population.py   vectorised Wright-Fisher model, read sampling, decoders
  archive.py      sequence-level end-to-end simulation
  reference.py    values reported in the paper
  experiments.py  reproduce all tables and figures, compare with the paper
  server.py       local web server and JSON API
web/              dashboard (HTML, CSS, JS)
results/          precomputed reproduction results
tests/            pytest suite
```

## Tests

```bash
pip install -r requirements-dev.txt
pytest
```

## Limitations

These are simulations of the model, not biological measurements. The report's
own caveats still apply: one damaged state per copy, a fixed population size,
the same fitness effect for every damaged state, and no horizontal gene
transfer or laboratory bottlenecks. Biological validation would mean following
an engineered strain over generations and comparing observed recovery with the
model.
