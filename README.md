# Transit radii and a shared stellar limb

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Research note](proof.pdf) · [TeX](proof.tex) · [Audit](audit.md) · [Development record](log.md)

Pages 1–2 give the model, conjecture, theorem and common scale example. Pages 3–5 locate the contacts. Pages 5–7 compare two transits using a shared primitive of the intensity. Pages 8–10 sharpen the single-transit bound using both contacts. Page 11 gives numerical checks and references. The joint dependence on the radius gap and photometric error remains open.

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
