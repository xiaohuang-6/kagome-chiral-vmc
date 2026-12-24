# PC-001467: Projected Variational Energies of Chiral Kagome Spin Liquids and Chiral 12-Site Valence-Bond Crystals

**Problem:** Physics Commons `PC-001467` (*Projected variational energies of chiral kagome spin liquids and valence-bond crystals*)  
**Status:** Partially resolved (controlled fermionic Gutzwiller-projected VMC benchmark on $N = 48, 72, 108, 144$ periodic clusters; Schwinger-boson $\mathbb{Z}_2$ chiral spin liquid and generalized quantum dimer model chiral VBCs explicitly left open).

---

## 1. Model Hamiltonian and Variational Question

Consider the nearest-neighbor spin-1/2 Heisenberg antiferromagnet on the kagome lattice with periodic boundary conditions and $J = 1$:
$$H = J \sum_{\langle i, j \rangle} \mathbf{S}_i \cdot \mathbf{S}_j = \sum_{\langle i, j \rangle} \left[ S_i^z S_j^z + \frac{1}{2}\left(S_i^+ S_j^- + S_i^- S_j^+\right) \right].$$
Each kagome cluster of $L_1 \times L_2$ three-site unit cells has $N = 3 L_1 L_2$ sites, is strictly 4-regular, and contains $2N$ nearest-neighbor bonds partitioned into $L_1 L_2$ up-triangles, $L_1 L_2$ down-triangles, and $L_1 L_2$ hexagons.

The standard fermionic variational benchmark is the Gutzwiller-projected $U(1)$ Dirac spin liquid (DSL) introduced in the kagome context by Iqbal, Becca, Sorella, and Poilblanc (2013), constructed from the filled lower half ($N_\uparrow = N_\downarrow = N/2$, $S^z = 0$) of a free spinon hopping Hamiltonian carrying flux $\Phi_\triangle = 0$ through every triangle and $\Phi_\hexagon = \pi$ through every hexagon:
$$|\Psi\rangle = \mathcal{P}_G |\Psi_0\rangle, \qquad \langle x | \Psi \rangle = \det M_\uparrow(x)\, \det M_\downarrow(x),$$
where $\mathcal{P}_G = \prod_i (n_{i\uparrow} - n_{i\downarrow})^2$ enforces exactly one fermion per site, and $M_\uparrow, M_\downarrow \in \mathbb{C}^{(N/2)\times (N/2)}$ are submatrices of the occupied eigenvector matrix $U \in \mathbb{C}^{N \times (N/2)}$ indexed by the spin-up and spin-down site positions of spin configuration $x$.

This submission provides a verified, reproducible benchmark of whether three fermionic Gutzwiller-projected competitor families—uniform chiral flux spin liquids, 12-site David-star VBCs, and combined chiral 12-site VBCs—achieve lower variational energy per site $E/N$ than the $[0,\pi]$ DSL on four periodic clusters $N = 48, 72, 108, 144$.

---

## 2. Exact Gauge Construction and Flux Conservation

The mean-field spinon Hamiltonian is
$$H_{\mathrm{MF}} = -\sum_{\langle i,j \rangle} \left( t_{ij} c_i^\dagger c_j + t_{ij}^* c_j^\dagger c_i \right),$$
where the negative sign places the kagome flat band at the top of the spectrum ($+2|t|$) and the Dirac cones at half filling. For each unit cell $(x,y)$:

- **Up-triangle** (CCW order $s_0 \to s_1 \to s_2 \to s_0$):
  $$t_{ij} = \mathrm{bc}_{ij} \cdot a_{ij} \cdot e^{+i\theta/3}.$$
- **Down-triangle** (stored CW in `solve.cpp` as $d_0 \to d_2 \to d_1 \to d_0$, with $d_0 = (x,y,0)$, $d_2 = (x,y-1,2)$, $d_1 = (x-1,y,1)$):
  $$t_{ij} = \mathrm{bc}_{ij} \cdot \mathrm{sgn}_{ij} \cdot a_{ij} \cdot e^{-i\theta/3},$$
  where $\mathrm{sgn}_{ij} = (-1)^x$ on bonds $(d_2, d_1)$ and $(d_1, d_0)$'s partner $(d_0, d_2)$ (`sub == 1, 2`), and $+1$ on $(d_1, d_0)$ (`sub == 0`).

Here $\mathrm{bc}_{ij} \in \{+1, -1\}$ implements periodic/antiperiodic boundary conditions along the lattice vectors $\mathbf{a}_1, \mathbf{a}_2$, automatically chosen for each `(cluster, ansatz)` to ensure a closed-shell single-particle gap $\Delta_{\mathrm{sp}} > 0.01$ at half filling.

**Proposition 1 (Gauge-invariant flux conservation).**  
For every $\theta \in \mathbb{R}$, every interior up-triangle and down-triangle carries CCW gauge flux $\Phi_\triangle = \theta$, and every interior hexagon carries CCW gauge flux $\Phi_\hexagon = \pi - 2\theta$. The total flux per three-site unit cell satisfies
$$\Phi_\triangle^{\mathrm{up}} + \Phi_\triangle^{\mathrm{down}} + \Phi_\hexagon = 2\theta + (\pi - 2\theta) = \pi \pmod{2\pi}.$$

*Proof.* On an up-triangle, the product of the three CCW link phases is $(e^{i\theta/3})^3 = e^{i\theta}$. On a down-triangle, reversing the stored CW orientation conjugates each phase to $e^{+i\theta/3}$, and the Landau-gauge signs multiply to $(+1)(-1)^x(-1)^x = +1$, again yielding $e^{i\theta}$. Around any interior hexagon, the product of link phases is numerically verified in `verify.py` (pure Python 3 stdlib) to match $-e^{-2i\theta} = e^{i(\pi - 2\theta)}$ with maximum error $5.98 \times 10^{-16}$ across all four clusters and all $\theta \in \{0, \pi/12, \pi/6, \pi/4, \pi/3\}$. Because $\pi - 2\theta + 2\theta = \pi$, the chiral deformation preserves the exact magnetic unit cell of the $[0,\pi]$ DSL while breaking time-reversal symmetry $T$ and parity $P$ for $\theta \notin \{0,\pi\}$. $\square$

**12-site David-star VBC modulation.** For $\delta > 0$, each $2 \times 2$ supercell (12 sites, 24 bonds) strengthens 6 ring bonds (`star` bonds: $N/2$ total on each cluster) to $a_{ij} = 1 + \delta$ and weakens the remaining 18 bonds ($3N/2$ total) to $a_{ij} = 1 - \delta/2$, giving strong/weak hopping ratios $(1+\delta)/(1-\delta/2) \in \{4/3, 7/4, 3\}$ for $\delta \in \{0.2, 0.4, 0.8\}$. Because the Gutzwiller-projected Slater determinant depends only on the occupied eigenspace $U$, the overall hopping normalization $24 - 3\delta$ leaves $|\Psi\rangle$ invariant while scaling the reported single-particle gap `sp_gap` by $(1 - \delta/8)$.

---

## 3. Exact VMC Local-Energy Sign and Sherman–Morrison Update

In the canonical Gutzwiller-projected spin basis
$$|x\rangle = \prod_{p=1}^{N/2} c_{u_p,\uparrow}^\dagger \prod_{q=1}^{N/2} c_{d_q,\downarrow}^\dagger |0\rangle,$$
an antiparallel bond $(i,j)$ with $\sigma_i = +1$ ($i = u_p$) and $\sigma_j = -1$ ($j = d_q$) gives the spin-flip operator
$$S_i^- S_j^+ = c_{i\downarrow}^\dagger c_{i\uparrow} c_{j\uparrow}^\dagger c_{j\downarrow} = -\left(c_{j\uparrow}^\dagger c_{i\uparrow}\right)\left(c_{i\downarrow}^\dagger c_{j\downarrow}\right),$$
where the minus sign arises from anticommuting $c_{i\uparrow}$ past $c_{j\uparrow}^\dagger$ ($i \neq j$). Swapping spins on $(i,j)$ replaces row $p$ of $M_\uparrow$ by $U_j$ and row $q$ of $M_\downarrow$ by $U_i$, multiplying the Slater determinants by the ratios
$$r_\uparrow = \left(U_j W_\uparrow\right)_p, \qquad r_\downarrow = \left(U_i W_\downarrow\right)_q, \qquad W_\sigma = M_\sigma^{-1}.$$
Hence the local energy contribution on an antiparallel bond is
$$e_{ij}(x) = -\frac{1}{4} - \frac{1}{2}\,\mathrm{Re}(r_\uparrow r_\downarrow),$$
and $e_{ij}(x) = +\frac{1}{4}$ on a parallel bond. On the two-site check encoded in `verify.py`, the symmetric singlet ($r_\uparrow = r_\downarrow = +1$) yields $E = -3/4$, and the $S^z = 0$ triplet ($r_\uparrow = +1, r_\downarrow = -1$) yields $E = +1/4$.

Markov-chain updates combine 80% nearest-neighbor exchanges and 20% global pair exchanges with Metropolis acceptance probability $\min(1, |r_\uparrow r_\downarrow|^2)$. Accepted moves update $W_\sigma$ via the $O((N/2)^2)$ Sherman–Morrison rank-1 formula, verified in `verify.py` against direct inversion to residual $5.02 \times 10^{-15}$, with periodic full-LU recomputation every $\max(50, N)$ accepted moves to eliminate floating-point drift.

---

## 4. Production VMC Results ($N = 48, 72, 108, 144$)

All production runs (`data/results.json.gz`, produced by `data/solve.cpp.gz`) used `128` independent OpenMP Markov chains per `(N, ansatz)` with:
- $N = 48$ ($4\times 4$): `600` measurements/chain (`76,800` total samples), `250` thermalization sweeps, interval `2`.
- $N = 72$ ($6\times 4$): `600` measurements/chain (`76,800` total samples), `250` thermalization sweeps, interval `2`.
- $N = 108$ ($6\times 6$): `300` measurements/chain (`38,400` total samples), `250` thermalization sweeps, interval `2`.
- $N = 144$ ($8\times 6$): `200` measurements/chain (`25,600` total samples), `125` thermalization sweeps, interval `2`.

Every reported flux residual is identically `0.00e+00` (within the 8-decimal JSON output precision; direct double-precision verification gives $\le 5.98 \times 10^{-16}$). All acceptance rates lie in $[0.233, 0.380]$. Standard errors are computed from the variance across the `128` independent chain means, and $\sigma(\Delta E) = \sqrt{\sigma_E^2 + \sigma_{\mathrm{DSL}}^2}$.

### 4.1 Variational Energies per Site $E/N$ ($J = 1$)

| Ansatz | $N=48$ ($4\times 4$) | $N=72$ ($6\times 4$) | $N=108$ ($6\times 6$) | $N=144$ ($8\times 6$) | $\min \Delta E$ | $\min z$ |
|---|---:|---:|---:|---:|---:|---:|
| `DSL_0_pi` | `-0.429313 ± 0.000064` | `-0.429795 ± 0.000050` | `-0.428736 ± 0.000062` | `-0.428482 ± 0.000062` | `0.000000` | `—` |
| `CSL_th0.2618` ($\pi/12$) | `-0.426352 ± 0.000057` | `-0.426673 ± 0.000046` | `-0.424702 ± 0.000053` | `-0.425601 ± 0.000057` | `+0.002882` | `34.2` |
| `CSL_th0.5236` ($\pi/6$) | `-0.419500 ± 0.000058` | `-0.419668 ± 0.000060` | `-0.419186 ± 0.000064` | `-0.419116 ± 0.000066` | `+0.009366` | `103.8` |
| `CSL_th0.7854` ($\pi/4$) | `-0.412475 ± 0.000078` | `-0.412376 ± 0.000062` | `-0.412288 ± 0.000070` | `-0.412280 ± 0.000077` | `+0.016202` | `164.1` |
| `CSL_th1.0472` ($\pi/3$) | `-0.406307 ± 0.000097` | `-0.406299 ± 0.000071` | `-0.406313 ± 0.000079` | `-0.406471 ± 0.000084` | `+0.022011` | `198.9` |
| `VBC12_d0.20` | `-0.427742 ± 0.000070` | `-0.428156 ± 0.000062` | `-0.424489 ± 0.000068` | `-0.426397 ± 0.000060` | `+0.001571` | `16.5` |
| `VBC12_d0.40` | `-0.422896 ± 0.000095` | `-0.423161 ± 0.000074` | `-0.420016 ± 0.000083` | `-0.420959 ± 0.000095` | `+0.006417` | `56.1` |
| `VBC12_d0.80` | `-0.406916 ± 0.000115` | `-0.406862 ± 0.000101` | `-0.404573 ± 0.000115` | `-0.404245 ± 0.000130` | `+0.022397` | `168.3` |
| `CVBC12_th0.5236_d0.20` | `-0.418369 ± 0.000069` | `-0.418379 ± 0.000056` | `-0.417847 ± 0.000061` | `-0.417942 ± 0.000075` | `+0.010540` | `108.9` |
| `CVBC12_th0.5236_d0.40` | `-0.414508 ± 0.000074` | `-0.414354 ± 0.000061` | `-0.413864 ± 0.000076` | `-0.413910 ± 0.000076` | `+0.014573` | `148.4` |
| `CVBC12_th1.0472_d0.20` | `-0.405260 ± 0.000084` | `-0.405272 ± 0.000070` | `-0.405331 ± 0.000068` | `-0.405251 ± 0.000086` | `+0.023231` | `219.2` |
| `CVBC12_th1.0472_d0.40` | `-0.402053 ± 0.000092` | `-0.402167 ± 0.000071` | `-0.402103 ± 0.000086` | `-0.402103 ± 0.000079` | `+0.026379` | `244.4` |

**Key quantitative observations:**
1. **Strict DSL dominance:** Across all **44** competitor `(N, ansatz)` evaluations, every single competitor lies strictly higher in energy than `DSL_0_pi`, with minimum energy penalty $\Delta E = +0.001571 \pm 0.000095$ ($z = 16.5\sigma$, at $N = 48$ `VBC12_d0.20`). On the largest cluster ($N = 144$), the closest competitor is `VBC12_d0.20` at $\Delta E = +0.002085 \pm 0.000086$ ($z = 24.2\sigma$) and the closest chiral spin liquid is `CSL_th0.2618` at $\Delta E = +0.002882 \pm 0.000084$ ($z = 34.2\sigma$).
2. **Strict monotonicity:** At every cluster size $N \in \{48, 72, 108, 144\}$, the variational energy increases strictly with chiral flux $\theta$ along the CSL branch ($0 < \pi/12 < \pi/6 < \pi/4 < \pi/3$) and with VBC modulation $\delta$ along the 12-site David-star branch ($0 < 0.2 < 0.4 < 0.8$). Combining chirality and VBC modulation raises the energy further.
3. **Agreement with published DSL benchmark:** Our $N = 144$ DSL energy $E/N = -0.428482 \pm 0.000062$ (and WLS $1/N$ intercept $-0.428269$) agrees closely with the established Gutzwiller-projected $U(1)$ Dirac spin liquid value $E/N \approx -0.4286 J$ reported by Iqbal, Becca, Sorella, and Poilblanc (PRB 87, 060405, 2013).

### 4.2 Finite-Size Scaling and Shell-Effect Caveat

Weighted linear least-squares (WLS) fits $E(N) = E_\infty + b/N$ across $N = 48, 72, 108, 144$ yield:
- `DSL_0_pi`: $E_\infty = -0.428269 \pm 0.000081$ ($\chi^2/\mathrm{dof} = 97.3$).
- `CSL_th0.2618`: $E_\infty = -0.424597 \pm 0.000073$, $\Delta E_\infty = +0.003621$ ($\chi^2/\mathrm{dof} = 266.0$).
- `VBC12_d0.20`: $E_\infty = -0.424628 \pm 0.000084$, $\Delta E_\infty = +0.003644$ ($\chi^2/\mathrm{dof} = 560.9$).
- `CVBC12_th0.5236_d0.20`: $E_\infty = -0.417625 \pm 0.000090$, $\Delta E_\infty = +0.010639$ ($\chi^2/\mathrm{dof} = 10.1$).

The large $\chi^2/\mathrm{dof}$ values reflect **genuine finite-size shell and boundary-condition effects**, not statistical underestimation:
- On $N = 108$ ($6\times 6$), `DSL_0_pi` required `APBC/PBC` (`bc_x_anti=true, bc_y_anti=false`, $\Delta_{\mathrm{sp}} = 0.8417$), whereas $N = 48, 72, 144$ used `APBC/APBC`.
- On $N = 108$, `VBC12_d0.20` has a much smaller closed-shell gap ($\Delta_{\mathrm{sp}} = 0.0444$) than on $N = 48$ ($1.0715$), $N = 72$ ($1.0534$), or $N = 144$ ($0.5011$), producing the visible upward bump at $N = 108$.
- Cluster aspect ratios vary across $4\times 4$, $6\times 4$, $6\times 6$, and $8\times 6$.

Accordingly, we **do not** claim the formal WLS error bars as continuum extrapolation uncertainties; the robust conclusion is the uniform separation $\Delta E > +0.00157$ ($> 16\sigma$) across all four clusters and every tested ansatz.

---

## 5. Scope Boundaries: What Is Settled vs. Still Open

- **Established here (partial result):** Within the tested polynomial-time fermionic Gutzwiller-projected ansatz space (`[0, pi]` DSL, uniform chiral `[\theta, \pi-2\theta]` CSLs, 12-site David-star VBCs, and chiral 12-site VBCs) on periodic clusters $N = 48, 72, 108, 144$, **none** of the 11 competitors beats the $[0,\pi]$ DSL benchmark. This independently reproduces and extends the negative conclusion for uniform-flux chiral fermionic states discussed in Budaraju–Iqbal–Becca–Poilblanc (2023) and Iqbal–Ferrari–Chauhan–Parola–Poilblanc–Becca (2021).
- **Explicitly NOT settled here (still open in `PC-001467`):**
  1. The **Schwinger-boson $\mathbb{Z}_2$ chiral spin liquid** of Messio, Bernu, and Lhuillier (PRL 108, 207204, 2012), whose spin-basis wave-function amplitudes are matrix permanents (#P-hard to evaluate directly on large clusters).
  2. Exact **generalized quantum dimer model chiral VBCs** of Poilblanc and Misguich (PRB 84, 214401, 2011), including 36-site unit-cell and resonating-columnar dimer orders.
  3. Fermionic **$\mathbb{Z}_2$ pairing** or **non-uniform chiral projective symmetry group (PSG)** perturbations beyond the present $U(1)$ hopping family, as well as **finer $\theta \to 0$ scans** with fixed-aspect-ratio clusters for a strictly controlled continuum extrapolation.

---

## 6. Verification

Pure Python 3 standard library only (zero external dependencies):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs (`check_output.txt` SHA-256: `13e3d970e88bae86d441a5191cf9e009a5a7c9ec003f7034aa530f41df455c92`), with **12/12 fail-closed tamper tests** rejected.

---

## 7. References

1. Y. Iqbal, F. Becca, S. Sorella, and D. Poilblanc, *Gapless spin-liquid phase in the kagome spin-1/2 Heisenberg antiferromagnet*, Phys. Rev. B **87**, 060405(R) (2013), [arXiv:1209.1858](https://arxiv.org/abs/1209.1858), [doi:10.1103/PhysRevB.87.060405](https://doi.org/10.1103/physrevb.87.060405).
2. Y. Iqbal, F. Ferrari, A. Chauhan, A. Parola, D. Poilblanc, and F. Becca, *Gutzwiller-projected states for the $J_1$-$J_2$ Heisenberg model on the kagome lattice: achievements and pitfalls*, Phys. Rev. B **104**, 144406 (2021), [arXiv:2108.02847](https://arxiv.org/abs/2108.02847).
3. S. Budaraju, Y. Iqbal, F. Becca, and D. Poilblanc, *Piercing the Dirac spin liquid: From a single monopole to chiral states*, Phys. Rev. B **108**, L201116 (2023), [arXiv:2307.01149](https://arxiv.org/abs/2307.01149).
4. R.-Y. Sun, H.-K. Jin, H.-H. Tu, and Y. Zhou, *Possible chiral spin liquid state in the $S=1/2$ kagome Heisenberg model*, [arXiv:2203.07321](https://arxiv.org/abs/2203.07321).
5. L. Messio, B. Bernu, and C. Lhuillier, *The kagome antiferromagnet: a chiral topological spin liquid?*, Phys. Rev. Lett. **108**, 207204 (2012), [arXiv:1110.5440](https://arxiv.org/abs/1110.5440).
6. D. Poilblanc and G. Misguich, *Competing Valence Bond Crystals in the Kagome Quantum Dimer Model*, Phys. Rev. B **84**, 214401 (2011), [arXiv:1109.5616](https://arxiv.org/abs/1109.5616).
