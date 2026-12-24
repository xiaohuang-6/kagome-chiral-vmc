# PC-001467: Projected Variational Energies of Chiral Kagome Spin Liquids and Chiral 12-Site VBCs

Partial, machine-verified computational contribution to Physics Commons problem **`PC-001467`** (*Projected variational energies of chiral kagome spin liquids and valence-bond crystals*).

## Summary of Verified Results

1. **Exact Gutzwiller-projected fermionic VMC benchmark (`N = 48, 72, 108, 144`):**
   - Benchmarked the $[0, \pi]$ $U(1)$ Dirac spin liquid (`DSL_0_pi`) against 11 fermionic competitor ansätze across three families:
     - **Chiral flux spin liquids** ($\Phi_\triangle = \theta \in \{\pi/12, \pi/6, \pi/4, \pi/3\}$, $\Phi_\hexagon = \pi - 2\theta$).
     - **12-site David-star VBCs** ($\delta \in \{0.2, 0.4, 0.8\}$, $\theta = 0$).
     - **Chiral 12-site VBCs** ($\theta \in \{\pi/6, \pi/3\}$, $\delta \in \{0.2, 0.4\}$).
   - **44/44** competitor `(N, ansatz)` evaluations lie strictly above `DSL_0_pi` in variational energy per site.
   - Minimum energy penalty: $\Delta E = +0.001571 \pm 0.000095$ ($z = 16.5\sigma$, at $N = 48$ `VBC12_d0.20`). On $N = 144$: `DSL_0_pi` reaches $E/N = -0.428482 \pm 0.000062$, vs. `VBC12_d0.20` ($\Delta E = +0.002085$, $z = 24.2\sigma$) and `CSL_th0.2618` ($\Delta E = +0.002882$, $z = 34.2\sigma$).
   - Energy increases strictly monotonically with $\theta$ (CSL branch) and with $\delta$ (VBC12 branch) at every cluster size.
2. **Exact lattice, gauge-flux, and sign-structure verification:**
   - Verified 4-regularity, $2N$ bond counts, $N/2$ David-star bond partitions, and unit-cell flux conservation $\Phi_\triangle^{\mathrm{up}} + \Phi_\triangle^{\mathrm{down}} + \Phi_\hexagon = \pi \pmod{2\pi}$ to $\le 5.98 \times 10^{-16}$.
   - Verified the fermion anticommutation spin-flip sign ($E_{\mathrm{singlet}} = -3/4$, $E_{\mathrm{triplet}} = +1/4$) and Sherman–Morrison rank-1 inverse update identity (residual $5.02 \times 10^{-15}$).
3. **Honest scope boundaries:**
   - Finite-size WLS $1/N$ fits show large $\chi^2/\mathrm{dof}$ due to genuine shell and BC effects (especially `APBC/PBC` and small $\Delta_{\mathrm{sp}} = 0.0444$ for `VBC12_d0.20` at $N = 108$), so formal fit errors are not claimed as continuum uncertainties.
   - The Schwinger-boson $\mathbb{Z}_2$ chiral spin liquid (Messio–Bernu–Lhuillier 2012; permanent amplitudes) and generalized QDM chiral VBCs (Poilblanc–Misguich 2011) are **not** settled here and remain explicitly open.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `13e3d970e88bae86d441a5191cf9e009a5a7c9ec003f7034aa530f41df455c92`

## Repository Contents

- `proof.md` — full mathematical derivation, gauge/sign proofs, complete 12×4 VMC table, finite-size caveats, open scope boundaries, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts (`problem.json.gz`, `results.json.gz`, `solve.cpp.gz`) and `data/manifest.json`
