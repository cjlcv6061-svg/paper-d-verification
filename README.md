# Paper D — Verification Repository

**Paper**: *Intrinsic Geodesic Bias of the Chevalier–Polarski–Linder Parameterization
on the BAO Fisher Manifold: A Coordinate-Invariant Framework for Dark Energy Tension*

**Author**: John Shun Leong Cheng (ORCID: 0009-0008-6812-0339)

---

## Script

`verify_paper_d.py` — reproduces all key claims:

| Claim | Paper D | Script result |
|-------|---------|---------------|
| $\Gamma^{w_a}_{w_0 w_0} > 0$ | $+7.59$ | $+7.78$ (~3%, DA-only) |
| $T_{1D}$ (CPL, $w_a$ direction) | $2.73\sigma$ | $2.98\sigma$ (~9%) |
| $d_{FR}$ (quadratic) | $5.54\sigma$ | $5.20\sigma$ (~6%) |
| $d_{FR}/T_{1D}$ | $2.03$ | $1.75$ (same order) |
| $h(z)$ threshold $\Omega_m = 1/9$ | exact | **exactly zero** ✓ |
| Jeffreys scaling $\propto 1/\lambda$ | Stage-V: $0.014\sigma$ | $0.014\sigma$ ✓ |

**Note on residual differences**: The ~5–10% discrepancies in Christoffel symbol,
$T_{1D}$, and $d_{FR}$ arise because our script uses DA-only observables with
equal per-bin uncertainties $\sigma_k = 0.0067$. Paper D uses the full
anisotropic DESI configuration including $D_H(z)$ bins. All qualitative results
(sign of Christoffel, $d_{FR} > T_{1D}$, $h(z)$ threshold, Jeffreys scaling) are
confirmed exactly or within numerical precision.

## Running

```bash
python verify_paper_d.py
```
