# One Star, Briefly Brighter

A reproducible, beginner-readable microlensing case study built from **360 public OGLE-IV I-band observations** of **OGLE-2023-BLG-0100**. The site does not ask visitors to tune unexplained sliders. It leads them through three falsifiable questions:

1. Is the star temporarily brighter than its long-term baseline?
2. Does a point-source/point-lens (PSPL) curve describe the event?
3. What do the residuals and the decade-long baseline reveal?

## Why the event changed

The previous version used OGLE-2023-BLG-0001. The official OGLE record flags that object as **“Variable, Mira”**, so it was not a defensible clean microlensing anchor. This version replaces it with OGLE-2023-BLG-0100, whose EWS record has no such warning and reports a conventional point-lens solution.

## Result

![OGLE-IV flux observations with reported one-sigma errors and a fitted point-lens curve above standardised residuals](assets/ogle-lightcurve-evidence.svg)

The figure shows the ±90-day window around peak. The fit uses all 360 observations, including the longer baseline. [Open the interactive light curve](https://biswajit1999.github.io/microlensing-event-lab/) or [read the cadence-sensitivity methods](research/2026-11-17/METHODS.md).

The offline fit uses

\[
u(t)=\sqrt{u_0^2+\left(\frac{t-t_0}{t_E}\right)^2},\quad
A(u)=\frac{u^2+2}{u\sqrt{u^2+4}},\quad
F(t)=F_sA[u(t)]+F_b.
\]

The repository fit finds:

- Einstein timescale: **24.06 days** (OGLE EWS: 23.802 ± 2.584 days)
- closest approach: **u₀ = 0.307** (OGLE EWS: 0.312 ± 0.052)
- peak magnification: **3.37×**
- PSPL+blend reduced χ²: **1.58**
- seven measurements with |standardised residual| > 3
- the no-blend PSPL model has the lower BIC; the extra blend term is not justified by this implementation

The constant-brightness model is decisively worse (ΔBIC ≈ 12,778 relative to PSPL+blend). That supports a transient lensing-shaped excursion; it does not determine a unique lens mass.

## Data provenance

- Event record: [OGLE-2023-BLG-0100](https://ogle.astrouw.edu.pl/ogle4/ews/2023/blg-0100.html)
- Raw photometry: [official OGLE `phot.dat`](https://www.astrouw.edu.pl/ogle/ogle4/ews/2023/blg-0100/phot.dat)
- Columns: HJD, I magnitude, magnitude error, seeing in pixels, sky level
- Source SHA-256: `63f39592308728c46747400f5a608fb7ecf1367014ac54658221ccfdd2878a2f`
- Retrieved: 2026-10-05

The original file is preserved at `data/ogle-2023-blg-0100-phot.dat`. `scripts/fit_ogle_event.py` converts magnitude to relative flux, propagates the reported magnitude errors, fits constant/unblended/blended hypotheses, and writes `data/ogle-2023-blg-0100-fit.json`.

## Reproduce

```bash
python -m pip install -r requirements-research.txt
python scripts/fit_ogle_event.py
npm run check
npm run validate:research
```

To regenerate the static figure from the committed fit, install Matplotlib and run `python scripts/plot_ogle_evidence.py`.

Serve the repository through HTTP because the page fetches JSON:

```bash
python -m http.server 8000
```

## Scientific boundary

The photometric PSPL fit constrains the event shape: t₀, tE, u₀ and flux terms. It does **not** uniquely infer lens mass, distance or transverse speed. Breaking that degeneracy requires additional information such as microlens parallax, finite-source effects, astrometric lensing, or lens-flux constraints. The page makes that limit part of the main argument rather than hiding it in a disclaimer.

## Citation

Data: OGLE-IV Early Warning System. Survey reference: Udalski, A., Szymański, M. K., & Szymański, G. (2015), *OGLE-IV: Fourth Phase of the Optical Gravitational Lensing Experiment*, Acta Astronomica, 65, 1.

## Author

Biswajit Jana, 2026. MIT License.

## Research evidence and downloads

- [Browse the evidence file index](evidence/manifest.json) or open `evidence.html` from the checkout to inspect previews and downloads.
- Start with [Ogle 2023 blg 0100 fit](data/ogle-2023-blg-0100-fit.json), [METHODS](research/2026-11-17/METHODS.md).

Run these commands from the repository root to rebuild the published evidence.

```sh
python scripts/evidence_catalog.py
python scripts/render_evidence_page.py
```

### Observing-condition residual audit

The [seeing audit](research/seeing-residual-audit.json) compares fixed-fit standardized residuals inside and outside ±90 days from peak, splitting at the baseline median seeing of 5.24 pixels. All seven >3-sigma residuals occur among 331 baseline measurements, versus none among 29 event-window measurements. This is an exploratory split with unequal group sizes; it does not establish a causal seeing effect or justify deleting points. Regenerate with `node scripts/audit_seeing_residuals.js`.


### Photometric likelihood sensitivity

[Executed comparison](research/ogle-likelihood-audit.json) refits the actual OGLE measurements using magnitude-space and propagated flux-space Gaussian errors, then tests additive uncertainty floors and a seeing cut. The unblended PSPL timescale and conditional profile intervals are retained separately. No lens-mass inference. Reproduce with `node scripts/audit_ogle_likelihood.cjs`.
