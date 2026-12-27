# Reconstructing the $Z^0$ Boson: Toy Monte Carlo vs. CERN CMS Open Data

A C++ physics analysis pipeline comparing a custom Toy Monte Carlo event generator against real dimuon collision data from the **CERN CMS Open Data** portal to reconstruct the $Z^0 \to \mu^+\mu^-$ resonance.

## Physics & Methodology
* **Toy Monte Carlo Generator (`generator.cpp`):** Simulates $Z^0 \to \mu^+\mu^-$ decays using a Breit-Wigner mass distribution, angular kinematics, detector momentum smearing, and combinatorial background, exporting events in CMS Open Data CSV format.
* **Invariant Mass Reconstruction (`reconstructor.cpp`):** Unified C++ reconstructor computing dimuon invariant mass from four-momenta in natural units ($c = 1$):
  $$M_{\mu\mu} = \sqrt{(E_1 + E_2)^2 - \|\vec{p}_1 + \vec{p}_2\|^2}$$
* **Selection Cuts & Background Rejection:**
  * Opposite-charge muon pairs ($Q_1 Q_2 = -1$)
  * Invariant mass window: $60\text{ GeV} \le M_{\mu\mu} \le 120\text{ GeV}$
  * Cosmic-ray muon veto: rejects ~40% of cosmic background via an acollinearity cut ($\pi - \alpha < 0.02\text{ rad}$)

## Key Results (CMS Open Data)
| Observable | Measured Value |
| :--- | :--- |
| Reconstructed $Z^0$ Signal Yield | $279 \pm 19$ events |
| Extracted Pole Mass ($M_Z$) | $91.01 \pm 0.16\text{ GeV}$ |
| Fit Quality ($\chi^2 / \text{ndf}$) | $47.8 / 45$ |

## Repository Contents
* `generator.cpp` — Toy Monte Carlo event generator for $Z^0 \to \mu^+\mu^-$.
* `reconstructor.cpp` — Invariant-mass reconstruction and selection-cut analysis code.
* `Z_Boson_CMS_Presentation.pdf` — Presentation slides covering $Z^0$ physics, CMS detector sub-systems, rest-frame kinematics, and Monte Carlo vs. real data comparison.

## Team & Supervision
* **Authors:** Mohammed El Maazouzi, Ahmed El Gana, Mohamed Boufdil — School of Applied and Engineering Physics (SAEP), UM6P, Ben Guerir, Morocco.
* **Supervisor:** Prof. Sidi Abdelmajid Ait Abdelkader.
