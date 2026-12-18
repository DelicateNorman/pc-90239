# PC-90239 · Magnetic Dirichlet rectangles

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), 50% each.

[Problem and prior work](https://github.com/OpenRSI-Foundation/physics-commons/issues/2388) · [PDF](proof.pdf) · [Proof and sources](submission/proof.md) · [Recorded checks](check_output.txt) · [Log](log.md) · [Selected research actions, drafts and output excerpts with UTC timestamps](trace/actions.jsonl)

**Partial result.** The square minimizes the ground energy for all fields of absolute value at most 40, with penalty at least half the squared difference of the sides. The strong field result gives the best logarithmic stability constant through its constant term, the asymptotically extremizing rectangle scale and the fixed-level prefactors. It does not give a numerical upper endpoint for the remaining field range.

From this directory, with assertions enabled, Python 3.12.3, python-flint 0.9.0 and NumPy 2.5.5:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B submission/certify.py
python3 -B submission/strip.py
```

These verify the finite inequalities used in the proof. NumPy proposes witnesses, Arb checks them. The following are supplemental (stress.py also uses SciPy 1.18.1 and mpmath):

```sh
python3 -B submission/stress.py
python3 -B submission/controls.py
```

Diagnostics include an independent assembly by direct quadrature, heat integration, an oscillator calculation, Gaussian distances, radial modes and negative controls. To build the PDF using Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, checks and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External works retain their terms.
