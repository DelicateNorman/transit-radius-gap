# Development record

2026-12-26. [Selected timestamped technical inputs](actions.jsonl) from OpenAI Codex (gpt-6.3-astra high). They include formulas during drafting and code before formatting, with unrelated work omitted.

1. We considered a single planet with unknown stellar intensity and realized that both tangencies carry the same unknown edge brightness. The leading coefficients separate the radius from that brightness.
2. An additional transit changes how the observed time maps to the same annulus of the star. We compared both curves at common radial depth, factoring their different integral operators through the same Abel primitive. This avoids an unbounded inverse on the measured curves.
3. We tested scale changes. Scaling the luminous star together with the planetary radii and trajectories would preserve the light curves exactly. We replaced the forbidden dark annulus by a permissible intensity depression with the same integrated loss.
4. We reworked the single-transit error estimate, keeping the timing shifts as well as the square-root cusp at the stellar limb. The third differences must use two scales to cancel the leading timing effect.
5. Checks included symbolic identities, a second implementation of the disk-overlap formula, numerical integration, parameter endpoints and an independent review of the analytic steps. We have no matching construction when the two radii approach one another.
