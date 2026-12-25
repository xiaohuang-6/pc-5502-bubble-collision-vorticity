# PC-5502: Direct Generation of Vortical Fluid Motion from Bubble Collisions in 3D Higgsless Phase Transitions

Machine-verified **partial computational result** for Physics Commons problem **`PC-5502`** (*Direct generation of vortical fluid motion from bubble collisions in cosmological phase transitions* — *"How much swirling motion do bubble collisions directly create in early-universe phase transitions, and how does it change the gravitational waves?"*).

> **Honest scope boundary:** All 16 archived runs (`data/results_0.json.gz`–`data/results_15.json.gz`, exact solver `data/solve.cpp.gz`) solve 3D periodic **Higgsless bag-EoS relativistic hydrodynamics** at $N = 512$ ($dx = 1$, $d_{\mathrm{wall}} = 1.0$, $\Delta t = 0.25$) for a **single random bubble realization** (`seed = 5502`, $N_b = 86$, $R_* = 115.994$, $\beta = v_w (8\pi \cdot 100)^{1/3}/N$) through $t_{\mathrm{end}} = t_{\mathrm{complete}} + 2 R_*$. They quantify direct collision-generated transverse/vortical fractions, their $U_f$ scaling, and the dimensionless LL / TT / mixed-LT gravitational-wave (GW) source split for $\alpha \in \{0.01, 0.05, 0.10, 0.30\}$ and $v_w \in \{0.40, 0.56, 0.70, 0.85\}$. **The reported $f_T$ values and fitted $U_f$ exponents are unconverged finite-$R_*/d_{\mathrm{wall}} = 116$ measurements** (at $\alpha = 0.30, d_{\mathrm{wall}} = 1.0$, $f_{T,v}^{\mathrm{end}}$ grows by `1.65×–3.04×` from $N = 64 \to 512$ and `1.43×–2.33×` from $N = 96 \to 512$; see Section 3.4). **All claims naming any single region (symmetric phase, broken phase, or wall) as the largest or dominant term of $\langle \mathbf{S}_T \cdot \mathbf{G} \rangle$ are withdrawn** (resolution-, discretization-, and definition-dependent, with `58.3%–87.9%` dissipative residual at $\alpha = 0.30, v_w \ge 0.56$ and opposite-sign cancellation in `14/16` shards; see Section 2.2). They **do not** include scalar-field wall backreaction / reheated-droplet slowing, multi-seed ensemble variance, an intermediate $N = 256$ run or $d_{\mathrm{wall}}/R_* \to 0$ continuum extrapolation, absolute cosmological $\Omega_{\mathrm{GW}} h^2$ normalization, or late-time decaying turbulence beyond $t_c + 2 R_*$.

## 1. Model & Numerical Scheme

- **Equations:** Perfect relativistic fluid with bag EoS $e = e_{\mathrm{th}} + \varepsilon$, $p = e_{\mathrm{th}}/3 - \varepsilon$, $w = 4 e_{\mathrm{th}}/3$, $c_s = 1/\sqrt{3}$, nucleation thermal energy $e_{\mathrm{th},0} = 1$, and strength $\alpha = \varepsilon_0 / e_{\mathrm{th},0}$.
- **Wall prescription (Higgsless constant-$v_w$):** $\varepsilon(\mathbf{x}, t) = \frac{\varepsilon_0}{2}\left[1 + \tanh\left(\frac{D(\mathbf{x}) - v_w t}{d_{\mathrm{wall}}}\right)\right]$, where $D(\mathbf{x}) = \min_n(|\mathbf{x} - \mathbf{x}_n|_{\mathrm{per}} + v_w t_n)$, $d_{\mathrm{wall}} = 1.0$. Energy-momentum $\partial_\mu T^{\mu\nu} = 0$ with $T^{\mu\nu} = T^{\mu\nu}_{\mathrm{fluid}} - \varepsilon g^{\mu\nu}$ (metric $(-,+,+,+)$) is solved in strict flux-conservative finite-volume form (MC-limited primitive reconstruction, Rusanov flux, SSP-RK2, periodic box, $\Delta x = 1$, $\Delta t = 0.25$).
- **Helmholtz L/T decomposition:** Evaluated on three fields: three-velocity $\mathbf{v}$, enthalpy-weighted four-velocity $\mathbf{q} = \sqrt{w}\gamma\mathbf{v}$ (satisfying $\langle |\mathbf{q}|^2 \rangle = K = \langle w u^2 \rangle$), and momentum density $\mathbf{S} = w \gamma^2 \mathbf{v}$. Transverse fractions are $f_{T,X} = \sum PT_X / \sum(PL_X + PT_X)$ (excluding $k = 0$).
- **GW stress-integral split:** Using $\mathbf{q} = \mathbf{q}_L + \mathbf{q}_T$, the anisotropic stress $q_i q_j$ splits into `LL` ($L_i L_j$), `TT` ($T_i T_j$), and `MIX_LT` ($L_i T_j + T_i L_j$). Each set is TT-projected onto orthonormal polarizations $e^+_{ij} = (e_{1i}e_{1j}-e_{2i}e_{2j})/\sqrt{2}$, $e^\times_{ij} = (e_{1i}e_{2j}+e_{2i}e_{1j})/\sqrt{2}$ and integrated against $e^{\pm ikt}$ (sampled every 2 steps, $\Delta t_s = 0.5$, cutoff $|k| \le \pi$). The archived GW arrays are raw unnormalized shell sums $\sum_{\mathrm{pol}}(|A_+|^2+|A_\times|^2)/N^6$; `FULL` sums the complex amplitudes $A_{\mathrm{LL}} + A_{\mathrm{TT}} + A_{\mathrm{MIX}}$ before squaring, so `cross = FULL - (LL + TT + MIX_LT)` measures coherent interference (predominantly `2 Re(A_LL A_MIX^*)`).
- **Transverse-momentum generation diagnostic (diagnostic-only; not flux-consistent):** Since $\partial_t S_i = -\partial_j(w u_i u_j) - \partial_i p_{\mathrm{th}} + \partial_i \varepsilon$, transverse projection eliminates both pressure and $\varepsilon$ gradients in the continuum, yielding globally $\frac{d}{dt}\frac{1}{2}\langle |\mathbf{S}_T|^2\rangle = \langle \mathbf{S}_T \cdot \mathbf{G}\rangle$ with $G_i = -\partial_j(w u_i u_j)$ (up to numerical/shock dissipation). In `data/solve.cpp.gz` (`diag()`, lines 266–283), $G_i$ is approximated by a **2nd-order centered finite difference** on cell primitives (`0.5*(wp*up[i]*up[j] - wm*um[i]*um[j])`) rather than the MC-limited Rusanov fluxes used to advance $\mathbf{S}$ in `rhs()`, and the pointwise integrand $\mathbf{S}_T \cdot \mathbf{G}$ (with globally Fourier-projected $\mathbf{S}_T$) is binned by hard thresholds: symmetric ($\varepsilon/\alpha > 0.999$), broken ($\varepsilon/\alpha < 0.001$), and wall ($0.001 \le \varepsilon/\alpha \le 0.999$, full thickness $2\,\mathrm{arctanh}(0.998)\,d_{\mathrm{wall}} \approx 6.91\,d_{\mathrm{wall}}$). Because of this discretization, threshold mask, nonlocal projection, and large dissipation, regional fractions are **diagnostic-only** (Section 2.2).

## 2. Main Results (16 Completed $N = 512$ Shards)

All 16 runs reached `final = true` with `fv_end = 0.0`, zero NaN/Inf, energy conservation $|\Delta E|/E_0 \le 2.00 \times 10^{-11}$, and momentum conservation $|\langle S_x \rangle| \le 1.09 \times 10^{-15}$. Here $U_f = [K_{\max}/(4/3 + \alpha)]^{1/2}$ is the peak RMS fluid velocity, $\kappa_{\mathrm{Esp}}$ is the Espinosa et al. (2010) fit, $\kappa_{1\mathrm{D}}$ is our independent 1D spherical hydro run at $N_r = 1024$ ($\Delta r = 0.5$), `sig/fl` is $f_{T,v,\mathrm{end}} / f_{T,v,\mathrm{floor}}$ (pre-collision floor at $f_v > 0.98, t > 50$), and `nonLL = 1 - LL/FULL = TT/FULL + MIX/FULL + cross/FULL`.

| Shard | $\alpha$ | $v_w$ | Regime | $\kappa_{\mathrm{Esp}}$ | $\kappa_{1\mathrm{D}}$ | $\kappa_{3\mathrm{D}}(f_v\!\approx\!0.99)$ | $K_{\max}/\alpha$ | $U_f$ | $f_{T,v}^{\mathrm{pk}}$ ($f_v\!<\!0.98$) | $f_{T,v}^{\mathrm{end}}$ | $f_{T,q}^{\mathrm{end}}$ | $f_{T,S}^{\mathrm{end}}$ | sig/fl | `TT/FULL` | `MIX/FULL` | `cross/FULL` | `nonLL` | diss/$I_r$ |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `results_0.json.gz` | 0.01 | 0.40 | deflag | 0.0267 | 0.0262 | 0.0248 | 0.0285 | 0.0146 | 0.0002 | 0.00016 | 0.00015 | 0.00036 | 3.6× | 7.31e-09 | 0.0002 | +0.0008 | 0.0009 | -0.126 |
| `results_1.json.gz` | 0.01 | 0.56 | deflag | 0.1134 | 0.1133 | 0.0708 | 0.0835 | 0.0249 | 0.0003 | 0.00023 | 0.00024 | 0.00084 | 10.5× | 1.38e-07 | 0.0007 | +0.0037 | 0.0044 | -0.571 |
| `results_2.json.gz` | 0.01 | 0.70 | deton | 0.0512 | 0.0479 | 0.0400 | 0.0359 | 0.0163 | 0.0001 | 0.00005 | 0.00005 | 0.00032 | 4.2× | 7.04e-09 | 0.0002 | +0.0030 | 0.0031 | -0.283 |
| `results_3.json.gz` | 0.01 | 0.85 | deton | 0.0210 | 0.0213 | 0.0200 | 0.0161 | 0.0109 | 0.0000 | 0.00002 | 0.00002 | 0.00015 | 4.5× | 5.95e-10 | 0.0000 | +0.0016 | 0.0016 | -0.098 |
| `results_4.json.gz` | 0.05 | 0.40 | deflag | 0.1095 | 0.1096 | 0.1053 | 0.1184 | 0.0654 | 0.0032 | 0.00231 | 0.00224 | 0.00596 | 44.7× | 1.46e-06 | 0.0025 | +0.0031 | 0.0056 | -0.099 |
| `results_5.json.gz` | 0.05 | 0.56 | deflag | 0.2592 | 0.2604 | 0.2203 | 0.2169 | 0.0885 | 0.0033 | 0.00268 | 0.00263 | 0.00867 | 107.1× | 6.90e-06 | 0.0052 | +0.0102 | 0.0155 | -0.556 |
| `results_6.json.gz` | 0.05 | 0.70 | hybrid | 0.3019 | 0.2721 | 0.1799 | 0.1526 | 0.0743 | 0.0013 | 0.00126 | 0.00130 | 0.00543 | 36.6× | 3.67e-06 | 0.0041 | +0.0164 | 0.0205 | -0.786 |
| `results_7.json.gz` | 0.05 | 0.85 | deton | 0.0990 | 0.0996 | 0.0930 | 0.0702 | 0.0504 | 0.0003 | 0.00033 | 0.00035 | 0.00285 | 51.7× | 2.21e-07 | 0.0010 | +0.0083 | 0.0092 | -0.300 |
| `results_8.json.gz` | 0.10 | 0.40 | deflag | 0.1877 | 0.1859 | 0.1810 | 0.2010 | 0.1184 | 0.0093 | 0.00647 | 0.00613 | 0.01744 | 92.3× | 1.06e-05 | 0.0070 | +0.0063 | 0.0133 | -0.097 |
| `results_9.json.gz` | 0.10 | 0.56 | deflag | 0.3517 | 0.3502 | 0.3144 | 0.2982 | 0.1442 | 0.0082 | 0.00698 | 0.00669 | 0.02108 | 187.3× | 2.95e-05 | 0.0108 | +0.0144 | 0.0252 | -0.558 |
| `results_10.json.gz` | 0.10 | 0.70 | hybrid | 0.4377 | 0.4241 | 0.3057 | 0.2549 | 0.1333 | 0.0054 | 0.00531 | 0.00513 | 0.01480 | 75.9× | 3.38e-05 | 0.0126 | +0.0254 | 0.0380 | -0.881 |
| `results_11.json.gz` | 0.10 | 0.85 | deton | 0.1857 | 0.1845 | 0.1714 | 0.1229 | 0.0926 | 0.0011 | 0.00113 | 0.00121 | 0.00882 | 112.4× | 2.39e-06 | 0.0032 | +0.0150 | 0.0182 | -0.473 |
| `results_12.json.gz` | 0.30 | 0.40 | deflag | 0.3874 | 0.3672 | 0.3738 | 0.4160 | 0.2764 | 0.0551 | 0.03123 | 0.03301 | 0.08331 | 97.9× | 2.13e-04 | 0.0297 | +0.0209 | 0.0508 | -0.218 |
| `results_13.json.gz` | 0.30 | 0.56 | deflag | 0.5342 | 0.5239 | 0.4980 | 0.4590 | 0.2904 | 0.0343 | 0.02735 | 0.02632 | 0.07151 | 231.3× | 2.57e-04 | 0.0316 | +0.0259 | 0.0578 | -0.583 |
| `results_14.json.gz` | 0.30 | 0.70 | hybrid | 0.6160 | 0.6090 | 0.5343 | 0.4192 | 0.2775 | 0.0210 | 0.02002 | 0.01865 | 0.04980 | 140.6× | 2.55e-04 | 0.0327 | +0.0320 | 0.0649 | -0.879 |
| `results_15.json.gz` | 0.30 | 0.85 | hybrid | 0.4550 | 0.4416 | 0.3890 | 0.2763 | 0.2253 | 0.0073 | 0.00726 | 0.00749 | 0.03502 | 153.2× | 6.24e-05 | 0.0176 | +0.0278 | 0.0455 | -0.816 |

**Segregated quality tiers (all 16 shards retained intact in `data/`):**
- **Floor-marginal (`alpha = 0.01`, `results_0..3.json.gz`):** Post-collision $f_{T,v}^{\mathrm{end}}$ lies only `3.6×–10.5×` above the pre-collision Cartesian discretization floor (and `results_3` has `6.3%` of $P_{T,v}$ at $k \ge \pi$ during collision). Excluded from power-law fits below.
- **Early thin-shell under-resolved (`results_1, 6, 10`):** Early-time $\kappa_{3\mathrm{D}}(f_v \approx 0.99)$ lies at `0.625×`, `0.661×`, and `0.721×` of converged 1D $\kappa_{1\mathrm{D}}$ because these points sit just below $c_s$ or $v_J$ where the shock shell is only a few grid cells wide at $d_{\mathrm{wall}} = 1.0$. (They match 1D $N_r = 128$ at comparable $R/d_{\mathrm{wall}}$ closely — see Section 4.)

### 2.1 Perturbative $U_f^2$ Scaling Law ($\alpha \in \{0.05, 0.10, 0.30\}$; Unconverged at $R_*/d_{\mathrm{wall}} = 116$)

Because linear acoustic motion is longitudinal ($\mathbf{v}_L = \mathcal{O}(U_f)$) and vorticity is generated quadratically via nonlinear advection / stress curl ($\mathbf{v}_T = \mathcal{O}(U_f^2)$), perturbative scaling predicts $f_{T,v}, f_{T,q} \propto U_f^2$, $\mathrm{MIX}_{LT}/\mathrm{FULL} \propto U_f^2$, and $\mathrm{TT}/\mathrm{FULL} \propto U_f^4$. Log-log fits at fixed $R_*/d_{\mathrm{wall}} = 116$ ($N = 512, d_{\mathrm{wall}} = 1.0$) across $\alpha = 0.05, 0.10, 0.30$ give:

| $v_w$ | $f_{T,v}^{\mathrm{end}}$ vs $U_f$ | $f_{T,q}^{\mathrm{end}}$ vs $U_f$ | $f_{T,S}^{\mathrm{end}}$ vs $U_f$ | `TT/FULL` vs $U_f$ | `MIX/FULL` vs $U_f$ | $f_{T,v}^{\mathrm{end}}$ vs $\alpha$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.40 | 1.81 | 1.88 | 1.83 | 3.46 | 1.71 | 1.45 |
| 0.56 | 1.96 | 1.94 | 1.77 | 3.05 | 1.52 | 1.29 |
| 0.70 | 2.09 | 2.01 | 1.68 | 3.20 | 1.56 | 1.51 |
| 0.85 | 2.06 | 2.05 | 1.66 | 3.76 | 1.95 | 1.72 |

*(**Unconverged caveat:** Both the $f_T$ amplitudes and the fitted $U_f$ exponents above are **unconverged** finite-$R_*/d_{\mathrm{wall}} = 116$ values: at $\alpha = 0.30, d_{\mathrm{wall}} = 1.0$, $f_{T,v}^{\mathrm{end}}$ grows by `1.79×` [$v_w = 0.40$], `2.50×` [$0.56$], `3.04×` [$0.70$], and `1.65×` [$0.85$] between $N = 64$ and $512$, and still by `1.45×`, `2.33×`, and `1.43×` between $N = 96$ and $512$ [$v_w = 0.40, 0.70, 0.85$]; `TT/FULL` grows by `2.66×–5.37×` between $N = 64$ and $512$. Sub-2 slopes for `MIX/FULL` and `TT/FULL` also reflect finite-amplitude saturation at $\alpha = 0.30$ and the larger momentum curl $\nabla(w\gamma^2)\times\mathbf{v}$, with $f_{T,S}$ exceeding $f_{T,v}$ by $2.5\times$–$4.8\times$.)*

### 2.2 Key Physical Conclusions

1. **Direct vorticity magnitude (unconverged at $R_*/d_{\mathrm{wall}} = 116$):** For $\alpha = 0.30$, velocity vorticity peaks at $f_{T,v} = 0.0551$ ($v_w = 0.40$, $f_v \approx 0.30$) and settles at $t_c + 2 R_*$ to $f_{T,v} = 0.0312$ ($v_w=0.40$), $0.0274$ ($0.56$), $0.0200$ ($0.70$), and $0.0073$ ($0.85$), while $f_{T,S}$ reaches $0.0833$. In `results_12` ($v_w=0.40, \alpha=0.30$), after $t_c$ the longitudinal energy $\sum P_{L,v}$ oscillates downward from $7.29\times 10^{-2}$ to $5.06\times 10^{-2}$ while $\sum P_{T,v}$ decays smoothly from $2.17\times 10^{-3}$ to $1.63\times 10^{-3}$; at $v_w = 0.85, \alpha = 0.30$ (`results_15`), $\sum P_{T,v}$ still grows by $+31.5\%$ over the $2 R_*$ post-completion window from nonlinear broken-phase shock collisions. Because `fT_v_end` is still growing rapidly with $R_*/d_{\mathrm{wall}}$ (Section 3.4), these values should not be read as continuum-converged amplitudes.
2. **GW impact depends strongly on wavenumber $kR^*$ (partial cancellation in the $k$-integrated ratio):** Across all 16 shards, the pure vortical self-term satisfies $\mathrm{TT}/\mathrm{FULL} \le 2.57 \times 10^{-4}$ ($0.026\%$), confirming the hierarchy compressional $>$ mixed $>$ purely vortical already reported by Correia et al. (2025, arXiv:2505.17824; Section 4). However, **the $k$-integrated shift $1 - \mathrm{LL}/\mathrm{FULL} = +4.55\%$ to $+6.49\%$ at $\alpha = 0.30$ is a partial cancellation between a positive low-$k$ shift and a negative high-$k$ shift**: in `1 < kR* <= 5`, $1 - \mathrm{LL}/\mathrm{FULL}$ is `+0.066` to `+0.156` (driven by positive coherent `LL–MIX` interference `+0.040` to `+0.126` plus `MIX_LT` `+0.020` to `+0.031`), whereas for `20 < kR* <= 50` it flips to `-0.057`, `-0.230`, `-0.172`, and `-0.164` at $v_w = 0.40, 0.56, 0.70$, and $0.85$ (and `-0.119` to `-0.482` in `50 < kR* <= 100`). Thus **the longitudinal (`LL`) part alone underestimates the low-$k$ GW spectrum and overestimates the high-$k$ spectrum** because coherent `LL–MIX` interference turns strongly negative across intermediate and high wavenumbers (remaining negative up to $kR^* \approx 185\text{--}296$, returning positive only in the negligible deep-UV tail carrying $< 10^{-5}$ of `FULL`).

   **Table: $kR^*$-binned GW stress decomposition at $\alpha = 0.30$ (`results_12..15.json.gz`, $R_* = 115.994$):**

   | $v_w$ | $kR^*$ bin | $n$ | `FULL` share | `LL/FULL` | `1 - LL/FULL` | `TT/FULL` | `MIX/FULL` | `cross/FULL` |
   |---:|---|---:|---:|---:|---:|---:|---:|---:|
   | 0.40 | `(1, 5]` | 3 | 0.8061 | 0.9337 | +0.0663 | 1.59e-04 | 0.0257 | +0.0404 |
   | 0.40 | `(5, 10]` | 4 | 0.1754 | 1.0113 | -0.0113 | 3.45e-04 | 0.0421 | -0.0537 |
   | 0.40 | `(10, 20]` | 7 | 0.0168 | 1.0310 | -0.0310 | 1.20e-03 | 0.0856 | -0.1178 |
   | 0.40 | `(20, 50]` | 21 | 0.0016 | 1.0566 | -0.0566 | 2.37e-03 | 0.1158 | -0.1748 |
   | 0.40 | `(50, 100]` | 35 | 4e-05 | 1.1192 | -0.1192 | 4.55e-03 | 0.1479 | -0.2717 |
   | 0.40 | `(100, max]` | 186 | <1e-5 | 1.1968 | -0.1968 | 9.23e-03 | 0.2420 | -0.4480 |
   | 0.56 | `(1, 5]` | 3 | 0.4540 | 0.8532 | +0.1468 | 2.65e-04 | 0.0307 | +0.1159 |
   | 0.56 | `(5, 10]` | 4 | 0.3755 | 0.9721 | +0.0279 | 1.91e-04 | 0.0278 | -0.0002 |
   | 0.56 | `(10, 20]` | 7 | 0.1471 | 1.0945 | -0.0945 | 3.11e-04 | 0.0354 | -0.1303 |
   | 0.56 | `(20, 50]` | 21 | 0.0227 | 1.2295 | -0.2295 | 7.66e-04 | 0.0820 | -0.3123 |
   | 0.56 | `(50, 100]` | 35 | 0.0007 | 1.3382 | -0.3382 | 1.56e-03 | 0.1395 | -0.4792 |
   | 0.56 | `(100, max]` | 186 | 2e-05 | 1.4796 | -0.4796 | 2.48e-03 | 0.2054 | -0.6875 |
   | 0.70 | `(1, 5]` | 3 | 0.3793 | 0.8437 | +0.1563 | 2.55e-04 | 0.0302 | +0.1259 |
   | 0.70 | `(5, 10]` | 4 | 0.3072 | 0.9073 | +0.0927 | 1.83e-04 | 0.0310 | +0.0615 |
   | 0.70 | `(10, 20]` | 7 | 0.1895 | 0.9874 | +0.0126 | 2.69e-04 | 0.0291 | -0.0168 |
   | 0.70 | `(20, 50]` | 21 | 0.1116 | 1.1718 | -0.1718 | 3.84e-04 | 0.0427 | -0.2149 |
   | 0.70 | `(50, 100]` | 35 | 0.0119 | 1.4820 | -0.4820 | 6.37e-04 | 0.1079 | -0.5905 |
   | 0.70 | `(100, max]` | 186 | 0.0004 | 1.7823 | -0.7823 | 1.55e-03 | 0.2565 | -1.0404 |
   | 0.85 | `(1, 5]` | 3 | 0.3703 | 0.8785 | +0.1215 | 4.87e-05 | 0.0198 | +0.1017 |
   | 0.85 | `(5, 10]` | 4 | 0.4112 | 0.9565 | +0.0435 | 3.94e-05 | 0.0123 | +0.0312 |
   | 0.85 | `(10, 20]` | 7 | 0.1585 | 1.0401 | -0.0401 | 9.48e-05 | 0.0183 | -0.0584 |
   | 0.85 | `(20, 50]` | 21 | 0.0541 | 1.1639 | -0.1639 | 2.07e-04 | 0.0360 | -0.2000 |
   | 0.85 | `(50, 100]` | 35 | 0.0054 | 1.3617 | -0.3617 | 3.33e-04 | 0.0711 | -0.4331 |
   | 0.85 | `(100, max]` | 186 | 0.0004 | 1.5734 | -0.5734 | 4.49e-04 | 0.1285 | -0.7023 |

   *Cancellation breakdown and zero-crossings ($\alpha = 0.30$):* $v_w = 0.40$: `+0.0534 - 0.0026 = +0.0508` (first negative bin $kR^* = 5.69$; deep-UV re-entry $186.5$); $v_w = 0.56$: `+0.0786 - 0.0208 = +0.0578` ($8.54$; $229.2$); $v_w = 0.70$: `+0.0920 - 0.0271 = +0.0649` ($17.08$; $260.5$); $v_w = 0.85$: `+0.0629 - 0.0174 = +0.0455` ($11.39$; $297.5$). The same low-$k$ positive to high-$k$ negative sign flip holds across $\alpha = 0.05$ and $0.10$ (`1 < kR* <= 5`: `+0.016` to `+0.094`; `20 < kR* <= 50`: `-0.020` to `-0.134`). Notice also that binwise `TT/FULL` reaches `2.37e-3` in `20 < kR* <= 50` and `9.23e-3` in `(100, max]` at $v_w = 0.40$ (tiny absolute GW power, `< 0.2%` of `FULL`), consistent with the shallower high-$k$ vortical slope noted in arXiv:2505.17824.

3. **Archived $\langle \mathbf{S}_T \cdot \mathbf{G} \rangle$ spatial-partition diagnostic (regional dominance claims WITHDRAWN):** Earlier revisions named the symmetric phase, broken phase (at `results_12`), or wall as the "largest" or "dominant" term of $\langle \mathbf{S}_T \cdot \mathbf{G} \rangle$. **Those statements are withdrawn.** The archived regional integrals below are retained solely to document the exact outputs of `data/results_*.json.gz` as **resolution-, discretization-, and definition-dependent diagnostics**, not physical dominance results, for four reasons:
   - **(a) Resolution / $R_*/d_{\mathrm{wall}}$ sign and ranking flip:** Re-running the untouched archived `data/solve.cpp.gz` at $\alpha = 0.30, v_w = 0.70, d_{\mathrm{wall}} = 1.0, \text{seed} = 5502$ (`args: 64 0.3 0.7 100 5502 2.0`; reproducing `data/convergence_checks.json.gz` identically on `Kmax/a`, `Kend/a`, `fTv_end`, `ST2_end`, `GW_LL`, `GW_TT`, `GW_MIX_LT`, `GW_FULL`, and `diss_over_int_r = -0.6054`) changes both the signs and the ordering relative to $N = 512$ (`results_14.json.gz`):

     | Resolution ($\alpha=0.30, v_w=0.70, d_{\mathrm{wall}}=1.0$) | $R_*/d_{\mathrm{wall}}$ | $I_{\mathrm{wall}}/I_r$ | $I_{\mathrm{broken}}/I_r$ | $I_{\mathrm{sym}}/I_r$ | diss/$I_r$ | $\Delta\frac{1}{2}\langle S_T^2\rangle/I_r$ | $L_1/I_r$ |
     |---|---:|---:|---:|---:|---:|---:|---:|
     | $N = 64$ (exact `solve.cpp` repro) | 14.5 | **+0.5430** | **+0.4570** | **+0.0001** | -0.6054 | +0.3946 | 1.00 |
     | $N = 512$ (`results_14.json.gz`) | 116.0 | **-0.6150** | **-0.4757** | **+2.0908** | -0.8788 | +0.1212 | 3.18 |

     Because the fixed wall mask $0.001 \le \varepsilon/\alpha \le 0.999$ spans $2\,\mathrm{arctanh}(0.998)\,d_{\mathrm{wall}} \approx 6.91\,d_{\mathrm{wall}}$, it absorbs the smeared hybrid shock precursor at $R_*/d_{\mathrm{wall}} = 14.5$ (`I_sym/I_r = 7.1e-5`, max $|\mathrm{rate\_sym}| = 4.11\times 10^{-8}$) but separates from it at $R_*/d_{\mathrm{wall}} = 116.0$ (`max |rate_sym| = 8.47e-4`). The $f_T$ convergence caveat does not cover these fractions, and no fixed-$R_*/d_{\mathrm{wall}}$ resolution study with flux-consistent $G$ has been performed.
   - **(b) Large dissipative / unaccounted residual (`58.3%–87.9%` at $\alpha = 0.30, v_w \ge 0.56$):** For $\alpha = 0.30$ and $v_w \ge 0.56$, `diss/I_r` $= (\Delta\frac{1}{2}\langle S_T^2\rangle - I_r)/I_r$ equals **`-0.5829`** ($v_w = 0.56$), **`-0.8788`** ($v_w = 0.70$), and **`-0.8156`** ($v_w = 0.85$): **`58.3%` to `87.9%` (`~58%–88%`) of the integrated source $I_r$ does not appear as growth of $\langle |\mathbf{S}_T|^2\rangle/2$** (only `41.7%`, `12.1%`, and `18.4%` remain). Across all 16 shards, `diss/I_r` is strictly negative and spans **`-0.0968` to `-0.8815`** (`9.7%–88.2%` unaccounted for).
   - **(c) Opposite-sign partial cancellation:** In **14 of 16 shards** (all except `results_3` and `results_7`), the three regional integrals carry opposite signs and partially cancel, so individual normalized fractions exceed unity (gross ratio $L_1/I_r = (|I_{\mathrm{wall}}|+|I_{\mathrm{broken}}|+|I_{\mathrm{sym}}|)/I_r$ reaches **`7.46`** at `results_6`: `+4.2285` vs `-3.2289`; and `1.62, 2.75, 3.18, 4.37` at $\alpha = 0.30$). At `results_12` ($\alpha = 0.30, v_w = 0.40$), `I_broken/I_r = +0.6970` and `I_sym/I_r = +0.6143` differ by only `0.0827` while `I_wall/I_r = -0.3113` partially cancels them.
   - **(d) Non-flux-consistent $G$, threshold mask, and nonlocal projection:** `diag()` evaluates $G_i$ with a 2nd-order centered difference on cell primitives instead of the MC-limited Rusanov fluxes used in `rhs()`, partitions cells using the arbitrary $\varepsilon/\alpha \in (0.001, 0.999)$ threshold ($\approx 6.91\,d_{\mathrm{wall}}$ wide), and dots $G_i$ with the globally Fourier-projected $\mathbf{S}_T$ (not independent regional projections of $\mathbf{G}$). (`rate_sym = 0` after $f_v = 0$ on all 16 shards, and $I_s \approx 0$ to $\le 10^{-10}$ for detonations.)

   **Archived $N = 512, d_{\mathrm{wall}} = 1.0$ diagnostic values (no region claimed physically dominant; `L1/Ir` measures opposite-sign cancellation):**

   | Shard | $\alpha$ | $v_w$ | $I_{\mathrm{wall}}/I_r$ | $I_{\mathrm{broken}}/I_r$ | $I_{\mathrm{sym}}/I_r$ | diss/$I_r$ | $\Delta\frac{1}{2}\langle S_T^2\rangle/I_r$ | $L_1/I_r$ | Opp. signs |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|---|
   | `results_0.json.gz` | 0.01 | 0.40 | -0.0210 | -0.0873 | +1.1083 | -0.1263 | +0.8737 | 1.22 | yes |
   | `results_1.json.gz` | 0.01 | 0.56 | -1.7290 | -0.6783 | +3.4073 | -0.5705 | +0.4295 | 5.81 | yes |
   | `results_2.json.gz` | 0.01 | 0.70 | +3.2203 | -2.2203 | +0.0000 | -0.2834 | +0.7166 | 5.44 | yes |
   | `results_3.json.gz` | 0.01 | 0.85 | +0.7147 | +0.2853 | +0.0000 | -0.0981 | +0.9019 | 1.00 | no |
   | `results_4.json.gz` | 0.05 | 0.40 | -0.0134 | -0.0084 | +1.0218 | -0.0985 | +0.9015 | 1.04 | yes |
   | `results_5.json.gz` | 0.05 | 0.56 | -1.8934 | -0.0887 | +2.9821 | -0.5558 | +0.4442 | 4.96 | yes |
   | `results_6.json.gz` | 0.05 | 0.70 | +4.2285 | -3.2289 | +0.0003 | -0.7864 | +0.2136 | 7.46 | yes |
   | `results_7.json.gz` | 0.05 | 0.85 | +0.8227 | +0.1773 | +0.0000 | -0.3004 | +0.6996 | 1.00 | no |
   | `results_8.json.gz` | 0.10 | 0.40 | -0.1251 | +0.1908 | +0.9344 | -0.0968 | +0.9032 | 1.25 | yes |
   | `results_9.json.gz` | 0.10 | 0.56 | -1.4447 | +0.1691 | +2.2756 | -0.5579 | +0.4421 | 3.89 | yes |
   | `results_10.json.gz` | 0.10 | 0.70 | +2.2562 | -1.7069 | +0.4507 | -0.8815 | +0.1185 | 4.41 | yes |
   | `results_11.json.gz` | 0.10 | 0.85 | +1.1116 | -0.1116 | +0.0000 | -0.4729 | +0.5271 | 1.22 | yes |
   | `results_12.json.gz` | 0.30 | 0.40 | -0.3113 | +0.6970 | +0.6143 | -0.2183 | +0.7817 | 1.62 | yes |
   | `results_13.json.gz` | 0.30 | 0.56 | -0.8741 | +0.4967 | +1.3773 | -0.5829 | +0.4171 | 2.75 | yes |
   | `results_14.json.gz` | 0.30 | 0.70 | -0.6150 | -0.4757 | +2.0908 | -0.8788 | +0.1212 | 3.18 | yes |
   | `results_15.json.gz` | 0.30 | 0.85 | +2.6856 | -1.6856 | +0.0000 | -0.8156 | +0.1844 | 4.37 | yes |

## 3. Code Audit & Auxiliary Verification (`data/convergence_checks.json.gz`)

### 3.1 Standalone Spectral & Primitive Unit Tests ($N = 16$)
- `prims()` inversion round-trip error ($e_{\mathrm{th}} \in [10^{-4}, 10^2]$, $v \le 0.995$, $\varepsilon \le 0.3$): **`4.227e-12`**.
- `TT` projector vs exact $T^*_{ij} \Lambda_{ij,kl} T_{kl}$ (incl. axis-aligned $\hat{k} = \pm\hat{z}$ branch and pure trace): **`2.220e-14`**; pure $k_i k_j$ stress TT residual: **`1.110e-16`**.
- `LTspec` r2c Parseval relative error: **`5.949e-16`**; pure gradient `fracT`: **`3.062e-46`**.

### 3.2 Latent Minor Code Findings Disclosed (Not Fatal)
1. **Even-$N$ Nyquist-plane symmetry defect in `projL()` / `LTspec()`:** On `nz == N/2` (and `|nx| == N/2`, `|ny| == N/2`), `kvec()` assigns $+k_z = +\pi$ to both $(n_x, n_y, N/2)$ and its conjugate partner $(-n_x, -n_y, N/2)$, breaking Hermitian symmetry in `projL()` (white-noise test at $N=16$: Hermitian violation `165.2`, real-space $\mathbf{q}_L \cdot \mathbf{q}_T / (\|\mathbf{q}_L\|\|\mathbf{q}_T\|) = 0.0176$). Fixing both functions by skipping/zeroing even-$N$ Nyquist planes (`if (N%2==0 && (std::abs(a)==N/2 || std::abs(b)==N/2 || c==N/2))`) was tested differentially at $N = 64$:
   - At $\alpha = 0.30, v_w = 0.85$: `fT_v` shifts by `-1.50e-4` rel (`-0.015%`), `GW_TT` by `-3.27e-4` rel (`-0.033%`), `GW_MIX` by `-2.29e-5` rel, `GW_FULL` by `0.000`.
   - At $\alpha = 0.01, v_w = 0.85$ (weakest corner): `fT_v` shifts by `-0.43%`, `GW_TT` by `+1.45%`, `GW_MIX` by `+0.04%`, `GW_FULL` by `0.000`.
   - At $N = 512$, total power in all modes $b \ge 255$ ($k \gtrsim \pi$, which is strictly larger than the Nyquist planes alone) is $\le 3.13 \times 10^{-6}$ of $P_{L,v}$ for all $\alpha \ge 0.05$ ($\le 9.67 \times 10^{-7}$ for $\alpha = 0.01$), so the archived $N = 512$ observables are unaffected at the $\lesssim 10^{-4}$ level. Note `data/solve.cpp.gz` is preserved untouched to match `data/results_*.json.gz`.
2. **Duplicate final timestamp:** `diag()` runs once after the `while (t < t_end)` loop even if the final checkpoint already wrote at `t_end`, adding 1 duplicate final row in `timeseries` and `snapshots` (harmless; deduplicated in time integrals).
3. **Diagnostic `G` discretization not flux-consistent:** `diag()` evaluates $G_i = -\partial_j(w u_i u_j)$ using a 2nd-order centered finite difference on cell primitives rather than the MC-limited Rusanov fluxes used to evolve $\mathbf{S}$ in `rhs()`, and partitions regions using hard thresholds $\varepsilon/\alpha \in (0.001, 0.999)$ ($\approx 6.91\,d_{\mathrm{wall}}$ wide). Together with shock/timestep dissipation (`diss/I_r = -0.5829` to `-0.8788` at $\alpha = 0.30, v_w \ge 0.56$), opposite-sign cancellation (`14/16` shards), and the `N = 64` vs `N = 512` ranking flip at $\alpha = 0.30, v_w = 0.70$, regional $\langle \mathbf{S}_T \cdot \mathbf{G} \rangle$ fractions are diagnostic-only (Section 2.2).

### 3.3 Independent 1D Spherical Validation & Single-Bubble Control
- **1D spherical Higgsless hydro** (exact geometric flux divergence, $N_r = 128\text{--}1024$, $d_{\mathrm{wall}} = 1.0$) converges to Espinosa et al. (2010) $\kappa_{\mathrm{Esp}}$ within $0.1\%\text{--}5\%$ across most points (and $9.9\%$ at the steep hybrid corner $\alpha = 0.05, v_w = 0.70$, where $N_r = 128\to 1024$ climbs `0.1920 -> 0.2252 -> 0.2545 -> 0.2721` vs `0.3019`). The 3D early-time $\kappa_{3\mathrm{D}}(f_v \approx 0.99)$ matches 1D $N_r = 128$ (similar $R/d_{\mathrm{wall}}$) to `0.06%–2.3%` in well-resolved regimes and quantitatively explains the shortfall of `results_1, 6, 10`. (Full 16-point table archived in `data/convergence_checks.json.gz`.)
- **Isolated single-bubble controls** ($\alpha = 0.30, N = 64$, measured before the shock reaches $L/2 = 32$): $f_{T,v} = 8.42\times 10^{-4}$ ($v_w=0.40$), $4.62\times 10^{-4}$ ($0.56$), $3.24\times 10^{-4}$ ($0.70$), $1.49\times 10^{-4}$ ($0.85$) — already **$37\times$–$62\times$ below** multi-bubble $N = 512$ `fT_v_end` (and $f_{T,S}$ is **$168\times$–$783\times$ below**). Total single-bubble `GW_FULL` lies in $[3.97\times 10^{-6}, 2.23\times 10^{-5}]$ ($\sim 10^6\times$ below multi-bubble $N=512$).

### 3.4 Grid Convergence & Wall-Thickness Separation ($\alpha = 0.30$, `seed = 5502`) — **Unconverged**

| $v_w$ | Run | $R_*/d_{\mathrm{wall}}$ | $d_{\mathrm{wall}}/dx$ | $K_{\max}/\alpha$ | $f_{T,v}^{\mathrm{pk}}$ | $f_{T,v}^{\mathrm{end}}$ | $f_{T,S}^{\mathrm{end}}$ | `TT/FULL` | `nonLL` | diss/$I_r$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.40 | $N=64, d=1.0$ | 14.5 | 1.0 | 0.3065 | 0.0427 | 0.01747 | 0.05769 | 8.00e-05 | 0.0400 | -0.283 |
| 0.40 | $N=96, d=1.5$ | 14.5 | 1.5 | 0.3184 | 0.0435 | 0.01977 | 0.06173 | 9.24e-05 | 0.0422 | -0.213 |
| 0.40 | $N=64, d=0.5$ | 29.0 | 0.5 | 0.3356 | 0.0465 | 0.01934 | 0.06366 | 1.06e-04 | 0.0398 | -0.355 |
| 0.40 | $N=96, d=1.0$ | 21.7 | 1.0 | 0.3443 | 0.0465 | 0.02153 | 0.06689 | 1.18e-04 | 0.0429 | -0.264 |
| 0.40 | $N=512, d=1.0$ | 116.0 | 1.0 | 0.4160 | 0.0551 | 0.03123 | 0.08331 | 2.13e-04 | 0.0508 | -0.218 |
| 0.56 | $N=64, d=1.0$ | 14.5 | 1.0 | 0.3079 | 0.0254 | 0.01095 | 0.04732 | 7.55e-05 | 0.0553 | -0.495 |
| 0.56 | $N=512, d=1.0$ | 116.0 | 1.0 | 0.4590 | 0.0343 | 0.02735 | 0.07151 | 2.57e-04 | 0.0578 | -0.583 |
| 0.70 | $N=64, d=1.0$ | 14.5 | 1.0 | 0.2470 | 0.0145 | 0.00659 | 0.03491 | 4.75e-05 | 0.0476 | -0.605 |
| 0.70 | $N=96, d=1.0$ | 21.7 | 1.0 | 0.2860 | 0.0148 | 0.00861 | 0.03985 | 8.53e-05 | 0.0518 | -0.699 |
| 0.70 | $N=512, d=1.0$ | 116.0 | 1.0 | 0.4192 | 0.0210 | 0.02002 | 0.04980 | 2.55e-04 | 0.0649 | -0.879 |
| 0.85 | $N=64, d=1.0$ | 14.5 | 1.0 | 0.1777 | 0.0078 | 0.00439 | 0.02789 | 1.84e-05 | 0.0332 | -0.543 |
| 0.85 | $N=96, d=1.0$ | 21.7 | 1.0 | 0.2064 | 0.0070 | 0.00509 | 0.03147 | 2.99e-05 | 0.0353 | -0.617 |
| 0.85 | $N=512, d=1.0$ | 116.0 | 1.0 | 0.2763 | 0.0073 | 0.00726 | 0.03502 | 6.24e-05 | 0.0455 | -0.816 |

**Exact growth factors at fixed $d_{\mathrm{wall}} = 1.0$ ($\alpha = 0.30$):**

| $v_w$ | $f_{T,v}^{\mathrm{end}}$ (`64→512`) | $f_{T,v}^{\mathrm{end}}$ (`96→512`) | $f_{T,q}^{\mathrm{end}}$ (`64→512`) | $f_{T,S}^{\mathrm{end}}$ (`64→512`) | $K_{\max}/\alpha$ (`64→512`) | `TT/FULL` (`64→512`) | `nonLL` (`64→512`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.40 | **1.79×** | **1.45×** | 1.74× | 1.44× | 1.36× | 2.66× | 1.27× |
| 0.56 | **2.50×** | n/a | 2.03× | 1.51× | 1.49× | 3.40× | 1.04× |
| 0.70 | **3.04×** | **2.33×** | 2.36× | 1.43× | 1.70× | 5.37× | 1.36× |
| 0.85 | **1.65×** | **1.43×** | 1.47× | 1.26× | 1.55× | 3.39× | 1.37× |

At fixed physical wall width $R_*/d_{\mathrm{wall}} = 14.5$ ($v_w = 0.40$), refining $N = 64 \to 96$ changes `fT_v_pk` by `+1.9%`, `nonLL` by `+5.5%`, and `fT_v_end` by `+13.2%`, while reducing `|diss/I_r|` from `0.283` to `0.213`. **At fixed $d_{\mathrm{wall}} = 1.0$, varying $R_*/d_{\mathrm{wall}}$ from `14.5` to `116.0` produces large, unconverged growth in $f_T$ and `TT/FULL`**: $f_{T,v}^{\mathrm{end}}$ grows by `1.79×` ($v_w = 0.40$), `2.50×` ($0.56$), `3.04×` ($0.70$), and `1.65×` ($0.85$) from $N = 64 \to 512$, and still grows by `1.45×`, `2.33×`, and `1.43×` from $N = 96 \to 512$ ($v_w = 0.40, 0.70, 0.85$; `vw = 0.56` has no $N = 96$ run archived). Accordingly, **all $f_T$ values, `TT/FULL` ratios, and fitted $U_f$ scaling exponents in this report are unconverged finite-$R_*/d_{\mathrm{wall}} = 116$ measurements**, not continuum limits; no intermediate $N = 256$ run or continuum extrapolation is included.

## 4. Literature Comparison

- **Hindmarsh, Huber, Rummukainen & Weir (2015)** [*PRD* **92**, 123009, arXiv:1504.03291] & **(2017)** [arXiv:1704.05871]: Established that acoustic (longitudinal) waves dominate GW production during weak/intermediate transitions, with the longitudinal velocity spectrum always much greater than the transverse part. Our Higgsless runs are consistent with this across $\alpha \le 0.30$ ($f_{T,v} \le 0.055$, $\mathrm{TT}/\mathrm{FULL} \le 2.57 \times 10^{-4}$ at $R_*/d_{\mathrm{wall}} = 116$).
- **Cutting, Hindmarsh & Weir (2020)** [*PRL* **125**, 021302, arXiv:1906.00480]: In full 3D scalar-field+fluid simulations, strong deflagrations form **reheated droplets** that slow bubble walls and push $\bar{v}_{\perp,\max}^2 / \bar{v}_{\max}^2$ up to **$0.65$** at $v_w = 0.24, \alpha = 0.34$, while detonations stay $\mathcal{O}(10^{-2})$. In contrast, our **constant-$v_w$ Higgsless** model removes wall slowing and reheated droplets, isolating the smaller **direct hydrodynamic collision contribution** ($f_{T,v} \le 0.055$ peak / $0.031$ end at $\alpha = 0.30, v_w = 0.40$, and $0.0073$ at $v_w = 0.85$ at $R_*/d_{\mathrm{wall}} = 116$).
- **Jinno, Konstandin & Rubira (2020)** [arXiv:2010.00971] & **Jinno, Konstandin, Rubira & Stomberg (2023)** [*JCAP* **02** (2023) 011, arXiv:2209.04369]: Introduced the hybrid and Higgsless 3D simulation frameworks adopted here to remove the microscopic Higgs wall thickness.
- **Caprini, Jinno, Konstandin, Roper Pol, Rubira & Stomberg (2025)** [*JHEP* **07** (2025) 217, arXiv:2409.03651]: Simulated Higgsless transitions at $\alpha = 0.0046, 0.05, 0.5$, reporting power-law kinetic-energy decay tied to nonlinearities and vorticity for intermediate and strong transitions. Consistent with that trend, our post-completion ratio $K_{\mathrm{end}}/K_{t_c}$ drops from `0.861` ($\alpha = 0.05$) to `0.718` ($\alpha = 0.30$) at $v_w = 0.40$ and from `0.791` to `0.676` at $v_w = 0.56$.
- **Correia, Hindmarsh, Rummukainen & Weir (2025)** [*PRD* **112**, 123546, arXiv:2505.17824, DOI: `10.1103/8wmq-f635`]: In large-scale scalar-order-parameter+relativistic-fluid simulations of two strong transitions (detonation $v_w = 0.92, \alpha_n = 0.67$ and deflagration $v_w = 0.44, \alpha_n = 0.5$), they analyzed velocity/shear-stress spectra and their unequal-time decorrelation functions, decomposing GW growth via three velocity power-spectrum convolutions (compressional, mixed compressional-vortical, and purely vortical). They **already reported that fully compressional production dominates, followed by the mixed mode, with purely vortical production negligible in comparison** (even in the strong deflagration where vortical modes comprise roughly half the kinetic energy and dominate over $20 \lesssim kR_* \lesssim 200$, though purely vortical emission carries a shallower high-$k$ slope).
- **What this partial result adds (including relative to arXiv:2505.17824):** Rather than establishing the compressional $>$ mixed $>$ vortical hierarchy for the first time, these 16 machine-verified constant-$v_w$ Higgsless runs at $N = 512$ ($R_*/d_{\mathrm{wall}} = 116$, unconverged) add: (i) a systematic 16-point $(\alpha, v_w)$ scan ($\alpha = 0.01\text{--}0.30, v_w = 0.40\text{--}0.85$) isolating direct collision-generated vorticity without scalar-field wall slowing or reheated droplets (with finite-$R_*/d_{\mathrm{wall}}$ $U_f$-scaling fits), (ii) a **direct amplitude-level GW stress split** (`FULL = |A_LL + A_TT + A_MIX|^2`) that resolves the **coherent `LL–MIX` interference** term as a function of $kR^*$ — showing a sign flip from positive `1 - LL/FULL` (`+0.066` to `+0.156` in `1 < kR* <= 5`) to negative (`-0.057` to `-0.230` in `20 < kR* <= 50` at $\alpha = 0.30$), so `LL` alone overestimates the high-$k$ spectrum and the $k$-integrated `4.55%–6.49%` is a partial cancellation, (iii) an archived 16-point spatial diagnostic of $\langle \mathbf{S}_T \cdot \mathbf{G} \rangle$ (strictly resolution-, discretization-, and definition-dependent; **regional dominance claims are withdrawn**, with `58.3%–87.9%` dissipative residual at $\alpha = 0.30, v_w \ge 0.56$, opposite-sign cancellation in `14/16` shards, and an $N = 64 \to 512$ ranking flip at $\alpha = 0.30, v_w = 0.70$ — see Section 2.2), and (iv) explicit 1D resolution, single-bubble floor, Nyquist-defect, and $R_*/d_{\mathrm{wall}}$ non-convergence diagnostics.

## 5. Independent Verification

Run with pure Python 3 standard library only:

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

`verify.py` verifies all 19 `data/manifest.json` SHA-256 and decompressed SHA-256 digests, conservation ($\Delta E/E_0 \le 5\times 10^{-11}$, $|\langle S_x\rangle| \le 5\times 10^{-15}$), monotonic $f_v \to 0$, exact $f_{T,v}/f_{T,q}$ reconstruction across all 304 snapshots, Parseval bounds vs $K$, exact Cauchy-Schwarz triangle inequalities across all 7,120 GW bins, dissipative $S_T$ residuals (`58.3%–87.9%` at $\alpha = 0.30, v_w \ge 0.56$), exact diagnostic phase-partition fractions, opposite-sign cancellation (`14/16` shards, max $L_1/I_r = 7.46$), absence of withdrawn `int_rate_dominant` keys, consistency of the `N = 64` vs `N = 512` ($\alpha = 0.30, v_w = 0.70$) resolution-flip check with `data/convergence_checks.json.gz`, Espinosa (2010) regimes, $U_f^2$ scaling fits, auxiliary anchor consistency and $d_{\mathrm{wall}}=1$ growth factors, `kR*`-binned `1 - LL/FULL` sign flip at $\alpha = 0.30$, and **7/7 fail-closed tamper tests** perturbing real observables. Verified byte-identical twice (`check_output.txt` SHA-256 `c5786b415a42301681cd7394421b1ed153a54133d39fea61fdf7393a1607be9b`).
