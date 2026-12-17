# PC-90196 · An obstruction to reducing the output by flag deletion

[Proof (PDF)](proof.pdf) · [Source](submission/proof.md) · [Local outputs](check_output.txt) · [Log](log.md) · [Technical excerpts](trace/actions.jsonl)

**Partial result** for [PC-90196](https://github.com/OpenRSI-Foundation/physics-commons/issues/2003). We do not determine the smallest output dimension for general channels. [Challenge #2306](https://github.com/OpenRSI-Foundation/physics-commons/issues/2306) already reports the 30-dimensional constructions. Here we prove an optimality statement within their orthogonally flagged family under maximally entangled tests.

For the 25-dimensional input splittings of [Fang](https://arxiv.org/pdf/2612.21033v1) and [Cheng, Lovitz and Wu](https://arxiv.org/pdf/2612.22733v1), retain at most five labels on each side with arbitrary independent probabilities. No pure input with entanglement entropy at least 3.182 nats or pure stabilizer input witnesses strict minimum output entropy subadditivity. See the theorem for six-label and local support extensions. The proof uses an ensemble of four inputs, relative entropy data processing and a pair of commuting observables for highly concentrated weights.

## Reproduce

From this directory with Python 3.12, assertions enabled:

~~~sh
python3 -IBS submission/verify.py
~~~

This is the entire computer-assisted part of the exclusion proof. It uses only the standard library and [the integer data](submission/witness.json). No solver, numerical eigensystem or external data are required. Each record contains 25 pairs of integers and six lists of root centers in **table order**, not cyclic order. To exercise rejection, add 10 to the very first center or add 1 to the first vector's first real part, separately, on a copy of the data.

For an independent diagnostic via the second paper's circuit:

~~~sh
python3 -m pip install mpmath==1.3.0 numpy==2.5.5
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/cross.py
~~~

This checks all 120 centers at 60 decimal digits and the algebra and joint-output identities at double precision. It is not used as a proof. The problem has no official checking program.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, 50% each, supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) performed research, derivations, programming, checking and drafting. Original text and data CC BY 4.0, original software Apache-2.0. Cited material retains its own terms.
