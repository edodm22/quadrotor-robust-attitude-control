# Robust Multivariable Attitude Control Design for the ANT-X Quadrotor UAV

Roll and pitch control of a small quadrotor in MATLAB: cascaded P/PID loops tuned with structured $H_\infty$ synthesis, then checked with μ-analysis and Monte Carlo simulation. On the linear model, the design is robustly stable for all parameters within ±3σ and up to ±15° of coupling between the axes, but it does not meet the damping requirement.

![Structured singular value of the coupled closed loop against frequency](docs/mu_analysis_coupling.png)

*Upper and lower bounds of the structured singular value μ for the coupled roll and pitch loops, with all parameters and the coupling angle uncertain. Robust stability requires μ to stay below 1 (0 dB, the top edge of the plot). The peak of the upper bound is 0.480, or -6.4 dB. The upper bound is jagged because of the numerical computation, but it is still a valid bound.*

## Problem

The plant is a linear model of the ANT-X quadrotor with three states per axis: velocity, angular rate and attitude angle. Roll is unstable in open loop, with a pole at +2.65 rad/s. The input $\delta$ is a normalised moment between -1 and 1.

- **Uncertainty:** five parameters per axis, with standard deviations between 1 and 4 %, and a rotation $\psi$ of up to ±15° that mixes the two inputs.
- **Performance:** on each axis, a response equivalent to a second-order system with $\omega_n \ge 10$ rad/s and $\xi \ge 0.9$.
- **Control effort:** $|\delta| \le 0.05$ for a ±10° doublet command.
- **Robustness:** stability for all parameters within ±3σ, with and without coupling.

## Approach

1. **Control law.** On each axis a P controller on the angle commands a PID controller on the angular rate. The derivative acts on the measured rate only.
2. **Synthesis.** `hinfstruct` tunes the gains to minimise

   ```math
   \gamma = \left\Vert \begin{matrix} W_p S \\ W_q Q \end{matrix} \right\Vert_\infty
   ```

   where $S$ and $Q$ are the transfer functions from the commanded angle to the angle error and to $\delta$, and $W_p$, $W_q$ are the weights that set the limits on them.
3. **Weights.** They were selected by hand, then passed to `fmincon` with the requirements as constraints. On the longitudinal axis the solver took no step. On the lateral axis it raised the steady-state error term of $W_p$ from 1e-4 to 2.8e-4 and changed the other parameters by less than 1 %. Both runs stopped with the damping constraint violated. The final γ is 0.990 (lateral) and 1.000 (longitudinal, 0.9999 before rounding), so the longitudinal axis also misses the internal limit γ ≤ 0.99.
4. **Robust stability.** The uncertainty is separated from the closed loop (M-Δ form). Stability is checked with the small-gain test and with μ, first on each axis and then on the coupled system.
5. **Monte Carlo.** Parameters are drawn from Gaussian distributions and $\psi$ from a uniform one. Sampling stops when the relative standard error of the mean of $\omega_n$, $\xi$ and maximum $|\delta|$ is below 0.5 %, which took 706 samples.

## Results

| Check | Requirement | Lateral (roll) | Longitudinal (pitch) | Outcome |
|---|---|---|---|---|
| **Nominal design** | | | | |
| $\omega_n$, complex pole pair | ≥ 10 rad/s | 16.63 rad/s | 16.50 rad/s | PASS |
| $\xi$, complex pole pair | ≥ 0.9 | 0.773 | 0.730 | **FAIL** |
| Maximum $\lvert\delta\rvert$, ±10° doublet | ≤ 0.05 | 0.0467 | 0.0493 | PASS |
| Settling time (2 %) | 0.47 s, target model | 0.43 s | 0.44 s | faster than target |
| Gain / phase margin, angle loop | none set | 26.8 dB / 71.9° | 25.1 dB / 71.9° | |
| Gain / phase margin, plant input $\delta$ | none set | +11.5 and -13.2 dB / 35.3° | +10.2 and -37.0 dB / 35.2° | |
| **Robust stability** | | | | |
| Peak μ, separate axes | < 1 | 0.0548 | 0.0465 | PASS |
| Peak μ, coupled axes | < 1 | 0.480 (both axes) | | PASS |
| **Monte Carlo, 706 samples** | | | | |
| Samples with $\omega_n \ge 10$ rad/s | > 95 % | 97.7 % | 93.5 % | PASS / **FAIL** |
| Samples with $\xi \ge 0.9$ | > 95 % | 87.8 % | 68.4 % | **FAIL** |
| Samples with $\lvert\delta\rvert \le 0.05$ | > 95 % | 100 % (worst of both axes) | | PASS |

The 95 % threshold was chosen by the group; the assignment does not set one. The Monte Carlo validation as a whole is **not passed**.

- **Damping.** $\xi$ is too low, yet the nominal response has no overshoot: a real pole (-10.2 rad/s lateral, -9.7 longitudinal) is slower than the real part of the complex pair, and the closed-loop bandwidth is about 8.8 rad/s.
- **Coupling.** With coupled axes the small-gain test gives 46.4, far above 1, and is inconclusive. μ accounts for the structure of the uncertainty and shows that the loop is stable.
- **Control effort.** It stays within the limit with little room: the largest value over all samples is 0.0494.
- **Settling time.** In 50.6 % of the samples, every step of the doublet settles within 1.05 times the target model's time, a limit also chosen by the group. The slowest takes 0.60 s.

Controller gains, with the derivative filter time constant fixed at 0.02 s:

| Axis | Angle $K$ [1/s] | Rate $K_p$ [s/rad] | Rate $K_i$ [1/rad] | Rate $K_d$ [s²/rad] |
|---|---|---|---|---|
| Lateral | 4.591 | 0.0273 | 6.4e-5 | -0.00105 |
| Longitudinal | 5.801 | 0.0201 | 0.108 | -0.00100 |

The synthesis does not constrain the sign of the gains and gives a negative derivative gain on both axes. `main.m` does not print the gains, the real poles or the margins at $\delta$; they were computed separately from the saved controllers.

![Closed-loop step responses compared with the target model](docs/closed_loop_step_response.png)

*Nominal step responses of roll and pitch against the target second-order model ($\omega_n$ = 10 rad/s, $\xi$ = 0.9). Both axes settle slightly sooner than the target, without overshoot.*

![Cross-axis response in the Monte Carlo simulation](docs/cross_coupling.png)

*Response of one axis to a ±10° doublet on the other. Left: all Monte Carlo samples and the nominal case, which has no coupling. Right: distribution of the peaks, up to 2.22° in roll (top) and 1.71° in pitch (bottom).*

## How to run

Tested with MATLAB R2025b. It needs the Control System, Robust Control and Optimization Toolboxes. From the repository folder, in a newly opened MATLAB session:

```matlab
main
```

The run takes about 4 minutes on an Apple M1 Pro. It prints the optimisation log and a report with the checks above, then opens 35 figures. It clears the workspace and closes open figures. A `stepinfo` warning during the optimisation does not stop the run.

A new session matters because the random restarts of the synthesis run before the random seed is set.

## Repository structure

```
main.m                       data, requirements, initial weights and sequence of the analyses
HinfTuningOptimizer.m        refinement of the weights with fmincon
MultirotorControlSystem.m    models, synthesis, robustness analysis, Monte Carlo, report and figures
docs/                        figures used in this page and submitted presentation
```

## Limitations

- **Some Monte Carlo values are assigned, not estimated.** $\omega_n$ and $\xi$ come from a second-order reduction of each sample. When it gives no valid second-order model, the code sets $\xi = 1$ and takes $\omega_n$ from a single pole. This happens in 47 longitudinal and 24 lateral samples, which include every sample with $\omega_n < 10$ rad/s (46 and 16). All of them have almost no coupling: their cross-axis peak is at most 0.2°. Without them $\omega_n$ passes in all samples on both axes, while $\xi \ge 0.9$ drops to 66.2 % (longitudinal) and 87.4 % (lateral). The longitudinal $\omega_n$ failure therefore comes from the assigned values; the damping failure does not.
- **Nominal and Monte Carlo values of $\omega_n$ and $\xi$ are not comparable.** The first come from the complex pole pair, the second from the reduced model.
- **The number of samples controls the error on the means, not on the percentages.** The 93.5 % has a 95 % confidence interval of about ±1.8 points, which includes the threshold.
- **Only robust stability was analysed, not robust performance.** μ is computed at 500 frequencies, with the coupling rotation approximated to second order in $\psi$.
- **The plant is linear**, without motor dynamics, delays, sensor noise or yaw. The tolerance to motor dynamics and delays is given by the margins at $\delta$, not by those of the angle loop: about 43 ms of pure delay on each axis, for the nominal model.

## Context

Group project for *Aerospace Control Systems*, Politecnico di Milano, academic year 2025/2026. Edoardo De Marchi, Fabio Amura and Luca Deli carried out all the work together. The course provided the model, its parameters and uncertainties, the P/PID architecture and the requirements. The weights, the code and the analyses are by the group.

The [submitted presentation](docs/presentation.pdf) is the version handed in for the exam and describes the work in more detail. Its numbers differ slightly from those on this page, which come from a run of the code in this repository. Some of its statements, on the Monte Carlo estimator, the overshoot and the control-effort margin, are superseded by this page. The PASS/FAIL outcomes are the same.

The code and the presentation are released under the [MIT License](LICENSE). The license does not cover the Politecnico di Milano logo and graphics used in the slides, which remain the property of the university.
