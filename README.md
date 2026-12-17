# State Estimation for an Active Quarter-Car Suspension

**Extended Kalman Filter, Particle Filter and Rauch–Tung–Striebel Smoother**

Course project for the *Identificazione e Stima* (Identification and Estimation) exam.
Authors: **Alberto Galligioni, Emanuele Rossi**. The presentation is dated 8 June 2026.

The project estimates the full state of a nonlinear active quarter-car suspension from two
noisy on-board sensors (an accelerometer and a LiDAR). It compares three estimators:

| Estimator | Where it runs | Main files |
|---|---|---|
| Extended Kalman Filter (EKF) | Simulink, inside a MATLAB Function block | `isi_simulink.slx`, `inizializzazione.m` |
| Rauch–Tung–Striebel (RTS) smoother | Offline MATLAB script, after the EKF simulation | `rauch_tung_strierel.m` |
| Particle Filter (PF), SIR with adaptive resampling | Standalone MATLAB script | `PF/Particel_filter.m`, `PF/Particel_video.m` |

The slides in `ISI.pdf` cover the theory and show the results.

---

## 1. System model

### 1.1 Physical model

A quarter-car with a sprung mass $m_s$ (chassis) and an unsprung mass $m_u$ (wheel and axle).
The suspension spring is nonlinear (Duffing-type, with a cubic stiffening term) and works in
parallel with a viscous damper. The tyre is modelled as a linear spring–damper. Two actuator
forces act on the system: $u_1$ (suspension actuator) and $u_2$.

$$
\delta_s = z_s - z_u, \qquad \delta_t = z_u - z_r
$$

$$
F_s = k_{s0}\,\delta_s + \alpha\,\delta_s^3 + b_s\,\dot\delta_s, \qquad
F_t = k_t\,\delta_t + b_t\,\dot\delta_t
$$

$$
m_s\,\ddot z_s = -F_s + u_1, \qquad
m_u\,\ddot z_u = F_s - F_t - u_1 + u_2
$$

Here $z_r(t)$ is the road profile. The exogenous **process disturbance** is the vertical road
velocity, $w = \dot z_r \sim \mathcal{WN}(0, \Sigma_w)$.

### 1.2 State-space form

$$
x = \begin{bmatrix} x_1 \\ x_2 \\ x_3 \\ x_4 \end{bmatrix}
  = \begin{bmatrix} \delta_s \\ \delta_t \\ \dot z_s \\ \dot z_u \end{bmatrix},
\qquad
\begin{cases}
\dot x_1 = x_3 - x_4 \\
\dot x_2 = x_4 - w \\
\dot x_3 = (-F_s + u_1)/m_s \\
\dot x_4 = (F_s - F_t - u_1 + u_2)/m_u
\end{cases}
$$

The filters use a forward-Euler discretisation with step $T_s = 1/f_\text{sensor}$
(`predizione_simul.m`). The Simulink "true" plant integrates the continuous-time equations.

### 1.3 Measurement model

$$
y = \begin{bmatrix} \ddot z_s \\ z_s - z_r \end{bmatrix} + v
  = \underbrace{\begin{bmatrix} (-F_s + u_1)/m_s \\ \delta_s + \delta_t \end{bmatrix}}_{h(x,u)} + v,
\qquad v \sim \mathcal N\!\left(0,\; R = \mathrm{diag}(\Sigma_\text{acc}, \Sigma_\text{lidar})\right)
$$

These outputs were chosen because the process noise $w$ does not appear in the measurement
equation. That keeps process noise and measurement noise uncorrelated, which the Kalman filter
assumes.

| Sensor | Measured quantity |
|---|---|
| InvenSense **MPU-6000** (IMU) | chassis vertical acceleration $\ddot z_s$ |
| Jenoptik **LDM72 OEM** (LiDAR) | chassis height above the road $z_s - z_r$ |

The manufacturers' datasheets are not included in this repository; they are available from InvenSense (TDK) and Jenoptik.

---

## 2. Repository layout

```
.
├── README.md
├── ISI.pdf                        # Presentation slides (Beamer, 29 pages, Italian)
├── inizializzazione.m             # Parameters, initial conditions, filter tuning, Simulink bus
├── isi_simulink.slx               # Main Simulink model: plant + sensors + EKF   (R2025b)
├── predizione_simul.m             # Discrete-time dynamics f(x,u,w)   (forward Euler)
├── stima_uscita_simul.m           # Measurement function h(x,u,v)
├── jacobian_dinamica.m            # Numerical Jacobians F = ∂f/∂x, D = ∂f/∂w
├── jacobian_uscita.m              # Numerical Jacobians H = ∂h/∂x, M = ∂h/∂v
├── errore_di_stima_plots.m        # Runs the model, plots EKF estimation error and true state
├── rauch_tung_strierel.m          # Runs the model, applies the RTS smoother offline, plots
├── PF/                            # Particle Filter (self-contained folder)
│   ├── Particel_filter.m          # Main PF script: estimation + plots
│   ├── Particel_video.m           # Same PF, also records an MP4 of the particle histograms
│   ├── predizione_simul_particles.m   # Vectorised dynamics for a 4×N particle matrix
│   ├── stima_uscita_simul_particles.m # Vectorised measurement function (2×N output)
│   ├── resampling_particel.m      # Multinomial (CDF-based) resampling
│   ├── predizione_simul.m         # Copy of the single-state dynamics (true system)
│   ├── stima_uscita_simul.m       # Copy of the measurement function (true measurement)
│   ├── inizializzazione.m         # Older parameter set (not used by the PF scripts)
│   ├── jacobian_*.m               # Older 5-state variants (not used by the PF scripts)
│   └── isi_simulink.slx           # Older plant-only Simulink model
└── .gitignore
```

Simulink caches (`slprj/`, `*.slxc`), MATLAB autosaves (`*.asv`), backups and the sensor
datasheets are excluded from version control (see `.gitignore`).

---

## 3. Requirements

- **MATLAB R2025b** or later. The `.slx` model was saved with R2025b and may not open in
  older releases.
- **Simulink**, for the EKF and RTS workflows.
- **Statistics and Machine Learning Toolbox**, for `mvnrnd` in the particle filter.
- Optional: video support for `VideoWriter` with the `MPEG-4` profile, needed only by
  `Particel_video.m`.

---

## 4. How to run

> Always run the scripts **from the folder that contains them**. The Simulink MATLAB Function
> blocks and the PF scripts call the helper functions (`predizione_simul`,
> `jacobian_dinamica`, …) by name, so those functions must be on the MATLAB path.

### 4.1 EKF (Simulink)

```matlab
cd 'identificazione dei sistemi incerti'
inizializzazione            % creates param, filter_param, x0, x0_hat, noise variances and the bus object
open_system('isi_simulink') % optional: inspect the model
sim('isi_simulink')         % stop time: 100 s
```

To run the simulation and plot everything in one step:

```matlab
errore_di_stima_plots       % EKF estimation error x - x̂ (4 subplots) and true state trajectories
```

### 4.2 RTS smoother (offline)

```matlab
rauch_tung_strierel
```

The script runs `inizializzazione` and the Simulink model, then reads the logged EKF signals
(`x_predizione`, `x_correzione`, `P_predizione`, `P_correzione`, `F`, `true_state_sampled`).
It runs the backward RTS recursion and plots:

- each component of the smoothed state $\hat x_{k|n}$,
- the trace of the smoothed covariance $P_{k|n}$,
- the smoothing error $\hat x_{k|n} - x_k$.

### 4.3 Particle Filter (pure MATLAB)

```matlab
cd PF
Particel_filter             % N = 10 000 particles, 20 s horizon, f_sensor = 300 Hz
Particel_video              % same algorithm at 500 Hz; saves distribuzione_particelle_PF.mp4
```

Both scripts define their own parameters at the top and do not need `inizializzazione.m`.
They still call `Simulink.Bus.createObject`, so Simulink must be installed.

---

## 5. Simulink model (`isi_simulink.slx`)

The top level contains three main parts.

1. **Plant.** A MATLAB Function block `physics_of_the_system(x, u, w, param)` computes
   $\dot x$, and an `Integrator` (initial condition `x0`) produces the continuous true state.
   - Input `u = [50000; 30000]` N (constant).
   - Process noise `w` comes from a `Random Number` block with mean `w_bar`, variance
     `Sigma_w`, and sample time `filter_param.Ts`.
2. **Sensors subsystem.** The model takes the true $\ddot z_s$ (from $\dot x_3$) and the
   true height $\delta_s + \delta_t$. It samples both with zero-order holds at
   `filter_param.Ts` ("IMU Sampling" and "Lidar Sampling") and adds white Gaussian noise
   with variances `Sigma_acc` (seed 1) and `Sigma_lidar` (seed 2).
3. **EKF subsystem.** A MATLAB Function block `EKF(x_hat, fs, height, u, param, filter_param)`
   with a `Unit Delay` (initial condition `x0_hat`) that feeds back the corrected estimate.
   `P`, `Q` and `R` are kept in `persistent` variables. Each step runs:
   - **Prediction.** $\hat x_{k+1|k} = f(\hat x_{k|k}, u, 0)$ and
     $P_{k+1|k} = F_k P_{k|k} F_k^\top + D_k Q D_k^\top$.
   - **Correction.** $L = P H^\top (H P H^\top + M R M^\top)^{-1}$ and
     $\hat x_{k|k} = \hat x_{k|k-1} + L\,(y_k - h(\hat x_{k|k-1}, 0))$.
     The covariance is updated with the **Joseph form**,
     $P = (I - LH) P (I - LH)^\top + L M R M^\top L^\top$.
   - The Jacobians $F, D, H, M$ come from **forward finite differences** with
     $\varepsilon = 10^{-8}$ (`jacobian_dinamica.m`, `jacobian_uscita.m`).
   - A third block, `compute_trace`, outputs $\mathrm{tr}(P)$ for monitoring.

**Logged to the workspace:** `x_predizione`, `x_correzione`, `P_predizione`, `P_correzione`,
`F`, `true_state_sampled`, and `errore_di_stima` (the true state minus the EKF estimate).
Several Scope blocks show the individual state components and errors.

Bus objects for `param` and `filter_param` are generated in `inizializzazione.m` through
`Simulink.Bus.createObject(sim_bus)`.

---

## 6. Particle Filter (`PF/`)

The particle filter is a Sequential Importance Resampling (SIR) filter. It simulates the true
system itself with `predizione_simul` and generates the noisy measurements with
`stima_uscita_simul`.

1. **Initialisation.** $x_0^{(i)} \sim \mathcal N(\hat x_0, P_0)$ with $P_0 = 0.1\,I$, and
   $W_0^{(i)} = 1/N$.
2. **Correction.** Each particle gets a predicted output
   $\hat y^{(i)} = h(x^{(i)}, 0)$, and the weights are updated with a Gaussian likelihood.
   The likelihood is computed in **log-space** for numerical stability:

   $$
   \log L_i = -\tfrac12\left(\frac{e_{1,i}^2}{\Sigma_\text{acc}} + \frac{e_{2,i}^2}{\Sigma_\text{lidar}}\right),
   \qquad L'_i = \exp\!\big(\log L_i - \max_j \log L_j\big)
   $$

   Subtracting the maximum leaves the normalised weights unchanged. It also prevents the
   underflow and `NaN` weights that the direct exponential produced when the innovations were
   large. If the weights still degenerate, the filter resets them to uniform and prints a
   warning.
3. **Estimate.** The state estimate is the weighted mean, $\hat x_k = X_k W_k^\top$. The
   weighted empirical covariance, $\Sigma_x$, is also stored.
4. **Resampling.** The filter computes $N_\text{eff} = 1/\sum_i (W^{(i)})^2$. When
   $N_\text{eff} < N/2$, it applies multinomial resampling: it builds the CDF of the weights,
   draws $N$ uniform samples and inverts the CDF (`resampling_particel.m`). After resampling,
   the weights are reset to $1/N$.
5. **Prediction.** Each particle is propagated with its own noise sample,
   $w^{(i)} \sim \mathcal N(0, \Sigma_w)$, using the vectorised model in
   `predizione_simul_particles.m`.

**Plots:** initial and final particle histograms; the state estimate; the estimation error;
$N_\text{eff}$ with the $N/2$ threshold and markers at resampling instants; and the estimated
variance of each state.

`Particel_video.m` also checks for `NaN` and `Inf` at every step. It plots the true and
estimated values on each histogram and saves the animation as
`distribuzione_particelle_PF.mp4`, with one frame every 10 steps at 20 fps.

---

## 7. RTS smoother

The smoother starts from the EKF's final filtered estimate $\hat x_{n|n}$ and runs backwards:

$$
C_k = P_{k|k}\,F_{k+1}^\top\,P_{k+1|k}^{-1}
$$

$$
\hat x_{k|n} = \hat x_{k|k} + C_k\big(\hat x_{k+1|n} - \hat x_{k+1|k}\big), \qquad
P_{k|n} = P_{k|k} + C_k\big(P_{k+1|n} - P_{k+1|k}\big)C_k^\top
$$

After each step, $P_{k|n}$ is symmetrised numerically.

---

## 8. Parameters

Values from `inizializzazione.m`, used by the EKF and RTS workflows:

| Symbol | Variable | Value | Unit | Meaning |
|---|---|---|---|---|
| $m_s$ | `ms` | 350 | kg | sprung mass (chassis) |
| $m_u$ | `mu` | 50 | kg | unsprung mass (wheel and axle) |
| $k_{s0}$ | `ks0` | 20 000 | N/m | linear suspension stiffness |
| $\alpha$ | `alpha` | 1·10⁵ | N/m³ | cubic (Duffing) stiffness |
| $b_s$ | `bs` | 1 500 | N·s/m | suspension damping |
| $k_t$ | `kt` | 180 000 | N/m | tyre stiffness |
| $b_t$ | `bt` | 150 | N·s/m | tyre damping |
| $u$ | — | [50 000; 30 000] | N | constant actuator inputs |
| $x_0$ | `x0` | [0.60; 0.15; 0; 0] | m, m/s | true initial state |
| $\hat x_0$ | `x0_hat` | $x_0 + [-0.05;\,0.05;\,0;\,0]$ | m, m/s | initial estimate |
| $P_0$ | `P0` | diag(0.01, 0.01, 0.001, 0.001) | — | initial covariance |
| $\Sigma_w$ | `Sigma_w` | 1·10⁻⁶ | m²/s² | process noise variance |
| $\Sigma_\text{acc}$ | `Sigma_acc` | 3.61·10⁻³ | m²/s⁴ | accelerometer noise variance |
| $\Sigma_\text{lidar}$ | `Sigma_lidar` | 9·10⁻⁴ | m² | LiDAR noise variance |
| $f_\text{sensor}$ | `f_sensor` | 50 | Hz | sampling rate ($T_s = 0.02$ s) |

The particle-filter scripts use their own values:

| | `Particel_filter.m` | `Particel_video.m` |
|---|---|---|
| $N$ particles | 10 000 | 10 000 |
| $f_\text{sensor}$ | 300 Hz | 500 Hz |
| $\Sigma_w$ | 1·10⁻⁴ | 1·10⁻⁶ |
| $P_0$ | 0.1 I | 0.1 I |
| $\hat x_0 - x_0$ | [−0.005; 0.005; 0; 0] | [−0.005; 0.005; 0; 0] |
| Horizon | 20 s | 20 s |

---

## 9. Notes and known quirks

- **Gravity.** `g` is defined and passed in `param`, but the dynamics do not use it. The
  states are deflections, and gravity is effectively balanced by the constant inputs `u`.
- **Leftover 5-state Jacobians.** `PF/jacobian_dinamica.m` and `PF/jacobian_uscita.m` are
  left over from a 5-state version of the model and use $\varepsilon = 10^{-6}$. The PF
  scripts do not call them. The up-to-date 4-state versions are in the root folder.
- **Older copies.** `PF/inizializzazione.m` and `PF/isi_simulink.slx` are older versions. The
  PF `.slx` contains only the plant. Use the files in the root folder for the EKF.
- **Unused variable.** A typo (`paramz.Sigma_w`) appears in `PF/inizializzazione.m` and
  `PF/Particel_filter.m`. The variable is never used, so it has no effect.
- **Time axis in the RTS script.** `rauch_tung_strierel.m` builds a uniform time axis if
  `tout` and the logged signals have different lengths.
- **File names.** Some names keep their original spelling (`Particel_*`,
  `resampling_particel`, `rauch_tung_strierel`). Rename them only together with every call
  site.
- **Generated files.** `slprj/`, `*.slxc`, `*.asv`, `*.bak` and `*.slx.original` are caches,
  autosaves or backups. They are listed in `.gitignore` and are not part of the repository.

---

## 10. References

- `ISI.pdf`: *Stima dello stato per sospensione attiva quarter-car – Filtro di Kalman Esteso
  e Filtro a particelle*, A. Galligioni and E. Rossi, 2026.
- InvenSense, *MPU-6000 and MPU-6050 Register Map and Descriptions*, Rev. 4.2.
- Jenoptik, *Laser distance sensor modules (LDS30 / LDM52 / LDM72 OEM)*, datasheet.
- H. E. Rauch, F. Tung, C. T. Striebel, "Maximum likelihood estimates of linear dynamic
  systems", *AIAA Journal*, 1965.
