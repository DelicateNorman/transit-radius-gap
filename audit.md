# Scope and checks

## Prior work and related problems

We read the primary papers cited on page 11 and searched for joint transit fitting, stellar limb darkening, nonparametric light curves, planetary radius degeneracies and similar sizes in multi-planet systems. We did not find a theorem giving the two-parameter deterministic modulus. Search coverage is incomplete. We do not attribute the question to those authors.

Physics Commons PC-90378 and its solution in issue 3476 concern a fixed known trajectory, known brightness and an unknown convex silhouette. Here both silhouettes are disks, both trajectories have unknown speed and impact parameter, and the unknown common intensity links two events. The recovered quantities and the discrepancy are different.

## Boundaries and regularity

* The allowed values keep the planets fully inside the star at mid-transit and exclude a central passage. In particular b²−k² ≥ 1−10k/3 ≥ 1/3. Both tangencies occur at nonzero speeds in the radial coordinate. The positive lower bound on limb intensity matters. A dark annulus would allow exact scale ambiguity.
* The limb profile need only be Lipschitz in the direction cosine. In projected radial depth its derivative can diverge as the inverse square root. Near the inner contact the Taylor polynomial is allowed to vary with the window. A direct pointwise second derivative bound at contact would be unjustified.
* The proof compares Abel primitives through bounded Volterra operations. Direct differentiation of noisy data would require a different error analysis. The separation expansion is evaluated at common radial depth. Different radii correspond to different physical times there.
* In the single-transit estimate we retained the leading timing term as a signed atom at depth zero. Ignoring that term would leave an error of order ε^(3/4)√w, larger than ε when w=ε^(2/5). The contrast removes the square-root power introduced by the atom.

## Independent calculations

The exact checks cover identities and error powers. They do not formalize compactness, regularity of the Volterra resolvent or the full proof. An independent derivation of the outer and inner coefficients and the separation determinant, followed by a review of the cutoff estimates and the atom sign, gave the same results.

Numerical checks use two sectors minus the triangle areas for uniform-disk overlap, and direct angular integration for a profile with a genuine square-root limb. In the dilation experiment, ring integration uses a change of variable at the tangencies and 48- and 96-point quadratures. Over the sampled grid the peak residual divided by h^(4/3) approaches about 0.22 for the larger planet. This is a diagnostic only. Neither the grid nor the analytic example determines the sharp constant.

No exposure averaging, correlated noise, stellar evolution or orbit constraints between events enter the estimates. They do not quantify survey precision. The example moves both radii together and does not bound errors in their ratio.
