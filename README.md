# Transit radii and a shared stellar limb

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Research note](proof.pdf) · [TeX](proof.tex) · [Audit](audit.md) · [Development record](log.md)

Pages 1–2 give the model, conjecture, theorem and common scale example. Pages 3–5 locate the contacts. Pages 5–7 compare two transits using a shared primitive of the intensity. Pages 8–10 sharpen the single-transit bound using both contacts. Page 11 gives numerical checks and references. Pages 12–19 add the matched-contact construction suggested in the [review of issue 9666](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666#issuecomment-8111808380), with the proof, slope repair and transfer to the second chord. It completes the lower bound. The remaining question is the upper bound with unknown contacts and gaps at least the 3/5 power of the photometric error.

Run from this directory using Python with assertions enabled.

~~~sh
sh run.sh
~~~

[Algebra checks](certify.py) use SymPy on the [constants](bench.json) and reject eleven altered inputs. [Independent numerical diagnostics](independent.py) use mpmath and NumPy. Compare with [sample output](output.txt) allowing roundoff differences. Tested with Python 3.12.3, SymPy 1.14.0, mpmath 1.3.0 and NumPy 2.5.5.

To rebuild the figure and PDF use Matplotlib (tested with 3.11.2) and TeX Live with newtx.

~~~sh
python3 -B figure.py
latexmk -pdf proof.tex
~~~

![Dilation residuals at two contacts and convergence as the fractional scale change decreases](transit.png)

## Matched contacts · 27 December 2026

~~~sh
python3 -B matched.py
python3 -B contact_audit.py
~~~

[Exact checks](matched.py) cover algebraic ingredients and reject five perturbations. [Independent quadrature](contact_audit.py) uses 65 decimal digits to test the half-integral identity on both sides, the inner residual after matching outer amplitudes, and a mass-preserving tent replacement of a pure logarithm against the disk kernel. It is not a computation of the entire profile or a proof of a supremum estimate. See the last two checks in [reference excerpts](revision-checks.jsonl).

[Revision record](revision.jsonl): eight technical drafting excerpts, three public progress excerpts and six selected tool outputs, with UTC timestamps. This supplements the original record. OpenAI Codex (gpt-6.3-astra high for the original, gpt-6.3-astra xhigh for the revision). Equal proposers: Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), 50% each including supervision and computing resources. Text and data CC BY 4.0; code Apache-2.0.
