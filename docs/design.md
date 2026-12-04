# Design notes

This document explains how the controller is built and why. The code is the reference:
equations here use the same names as [`src/nmpc.cpp`](../src/nmpc.cpp) and
[`src/qp_solver.cpp`](../src/qp_solver.cpp).

## 1. Interface

Both controllers implement `mpc::PathTracker` ([`tracker.hpp`](../include/mpc/tracker.hpp)),
which has the shape of a Nav2 controller plugin. It takes the localisation pose and the wheel
odometry, and returns a body velocity command (v, ω) for the next period. The path is a
sequence of straight lines and circular arcs, like the output of a lattice or Dubins planner.
Pose and curvature are evaluated exactly from the segment geometry
([`path.cpp`](../src/path.cpp)).

## 2. Prediction model

State x = (x, y, θ, v, ω), input u = (a, α):

```text
x' = v cos θ      y' = v sin θ      θ' = ω + β v      v' = a      ω' = α
```

- **Velocities are states and accelerations are inputs.** Acceleration limits then become
  bounds on the inputs, and the command sent to the base, (v, ω) of the first predicted step,
  is continuous by construction.
- **β is a curvature bias [1/m]** estimated online (section 6). It is zero for an ideal base.
- **Discretisation:** one explicit RK4 step per prediction step (dt = 50 ms), with the input
  held constant.
- **Jacobians:** `linearize()` evaluates the same templated RK4 code with forward-mode dual
  numbers carrying 7 derivative components ([`autodiff.hpp`](../include/mpc/autodiff.hpp)).
  This gives the exact A = ∂f/∂x and B = ∂f/∂u in one pass. `test_model` compares them with
  central finite differences.

## 3. Path projection

Errors are measured relative to the path point closest to each predicted pose, so each
predicted state needs a projection. `Path::project(px, py, s_lo, s_hi)` works in three steps:

1. A coarse search over samples every 2 cm inside the window [s_lo, s_hi].
2. A projection onto the chords next to the best sample.
3. Up to three Newton steps on the exact geometry, solving f(s) = t(s)·(p(s) − q) = 0 with
   f'(s) = 1 + κ n·(p − q). This removes the chord error on arcs: projections are exact to
   1e-9 m in `test_path`.

The window is what makes self-crossing paths work. The current pose is searched in
[s − 0.25, s + 0.5] around the last progress, and predicted state k in
[s_{k−1}, s_{k−1} + |v_k| dt + 0.2]. At the crossing of the figure eight the other branch is
never inside the window.

## 4. Optimal control problem

Horizon N = 40 steps (2 s). For k = 1 … N, with p_k = (x_k, y_k) and the reference point
(p_ref, θ_ref, κ) at the projection s_k:

| Term | Expression | Weight |
|---|---|---|
| lateral error | (n_ref · (p_k − p_ref))², with n_ref the path normal | 40 (×5 at k = N) |
| heading error | (θ_k − θ_ref)², reference unwrapped next to θ_k | 3 (×5 at k = N) |
| speed | (v_k − v_ref(s_k))² | 1 |
| yaw rate | (ω_k − (κ − β) v̄_k)² | 0.1 |
| past the goal | (t_ref · (p_k − p_goal))², only once s_k has reached the end | 40 (×5 at k = N) |
| inputs, k = 0 … N−1 | a_k², α_k² | 0.2, 0.02 |

Each square w·(a x − b)² enters the QP as Q += 2w aᵀa, q −= 2wb aᵀ, with the
linearisation point (v̄, ω̄) taken from the current plan.

The **speed reference** is

```text
v_ref(s) = min( v_cruise,  v_curve(κ(s)),  √(2 · 0.5 m/s² · (L − s)) )
v_curve(κ) = min( v_max,  √(0.97 a_lat / |κ|),  ω_max / |κ|,  v_wheel / (1 + b|κ|/2) )
```

The first version of the controller tracked v_cruise on curves as well. Where the
lateral-acceleration constraint was active, it then traded about 2.5 cm of lateral error for
speed. With v_curve, the speed reference never asks for more than the constraints allow, so
the two no longer fight. The stopping profile (0.5 m/s², below a_max) gives the robot margin
to follow it, and the past-the-goal term stops it from overshooting.

**Constraints**, on every stage:

| Constraint | Rows | Stages |
|---|---|---|
| \|a\| ≤ 0.8 m/s², \|α\| ≤ 3 rad/s² | 4 | k = 0 … N−1 |
| 0 ≤ v ≤ 1 m/s, \|ω\| ≤ 1.5 rad/s | 4 | k = 1 … N |
| wheel rim speeds \|v ± ω b/2\| ≤ 1.2 m/s (b = 0.45 m) | 4 | k = 1 … N |
| lateral acceleration \|v (ω + β v)\| ≤ 0.97 · 0.8 m/s² | 2 | k = 1 … N |

That makes 560 inequalities in total.

- **Lateral acceleration** g(v, ω) = vω + βv² is linearised at the plan:
  (ω̄ + 2βv̄) v + v̄ ω ≤ a_lat + v̄ω̄ + βv̄², and the same with the opposite sign.
- **The 3 % margin** absorbs what the model doesn't know, mainly the wheel-speed lag. With
  it, the true lateral acceleration in simulation peaks at 0.77 m/s².
- **The wheel-speed rows** are implied by the yaw-rate and lateral-acceleration rows for
  0 ≤ v ≤ 1 m/s with the default limits. They become active if a_lat_max is raised, so they
  stay in the problem.

## 5. Real-time iteration

Every period, `Nmpc::compute()`:

1. reads the pose, unwraps its heading next to the previous one, and takes the velocity
   states from the command integrator (the last commanded v, ω), not from the noisy odometry;
2. updates the bias filter (section 6);
3. shifts the previous input sequence by one step (the last input is set to zero);
4. simulates and linearises the plan, computes the projections and builds the QP;
5. solves one QP and sends (v_1, ω_1).

The first call runs 5 such iterations, because there is no previous plan to start from. If a
QP fails (iteration limit or a failed factorisation), the shifted previous plan is used. It is
dynamically consistent and within the input bounds. No fallback occurred in any test.

This is the real-time iteration scheme of Diehl et al. [1]: one Newton-type step per sampling
instant, warm-started from the shifted solution, which tracks the optimum as it moves.

## 6. Curvature-bias estimator

A right wheel with radius (1 − ε) times nominal changes the true yaw rate to
ω_true ≈ ω − (ε/b) v. Odometry uses the nominal radii, so it cannot see this. Without
compensation, the MPC settles about 5 mm off the path on a straight at cruise speed. It has
no integral action, so a constant disturbance leaves a constant error.

Following the disturbance-model approach to offset-free MPC [2], a two-state Kalman filter
estimates z = (θ, β):

```text
predict:   θ⁻ = θ + (ω̄_odom + β v̄_odom) dt     (odometry averaged over the period)
           F = [1  v̄ dt; 0  1],   P⁻ = F P Fᵀ + diag((1e-3)², (5e-4)²)
correct:   innovation y = unwrap(θ_meas, θ⁻) − θ⁻,  S = P⁻₀₀ + (0.01)²
           K = P⁻[:,0] / S,   z ← z + K y,   P ← (I − K [1 0]) P⁻
```

The estimate is clamped to ±0.1 m⁻¹. It enters the prediction model (θ' = ω + βv), the
yaw-rate reference ((κ − β) v̄) and the lateral-acceleration constraint. The MPC still uses
the raw localisation pose as its initial state, so it sees the same noise as the baseline. In
simulation β̂ reaches the true −0.033 m⁻¹ in about 2 s. The bias is a property of the base,
so `reset()` keeps it.

## 7. QP solver

The QP has optimal-control structure:

```text
min  Σ_k ½ x_kᵀQ_k x_k + q_kᵀx_k + ½ u_kᵀR_k u_k + r_kᵀu_k   (+ terminal x_N terms)
s.t. x_{k+1} = A_k x_k + B_k u_k + c_k,   x_0 given
     C_k x_k + D_k u_k + s_k = d_k,   s_k ≥ 0
```

`RiccatiIpm` is a primal-dual interior-point method [3, 4].

**Dynamics kept satisfied.**
- The iterate starts from a forward simulation of the input guess.
- Every direction satisfies Δx_0 = 0 and Δx_{k+1} = A_k Δx_k + B_k Δu_k.
- The costates are therefore never iterated. They follow backward from stationarity in x:
  π_N = ∇_{x_N}L, π_k = ∇_{x_k}L + A_kᵀπ_{k+1}.
- The dual residual is what remains of stationarity in u: ∇_{u_k}L + B_kᵀπ_{k+1}.

**Newton step.** Eliminating Δs and Δλ, with W = diag(λ/s), r_p = Cx + Du + s − d and the
complementarity residual r_c, leaves an equality-constrained LQ problem with:

```text
Q̃ = Q + CᵀWC,   R̃ = R + DᵀWD,   S̃ = DᵀWC,   g̃ = r_d + [C D]ᵀ (W r_p − r_c / s)
```

It is solved by a Riccati recursion:

```text
P_N = Q̃_N
G_k = R̃_k + B_kᵀ P_{k+1} B_k = L_k L_kᵀ        (2×2 Cholesky)
H_k = S̃_k + B_kᵀ P_{k+1} A_k,   K_k = −G_k⁻¹ H_k
P_k = Q̃_k + A_kᵀ P_{k+1} A_k + H_kᵀ K_k
p_N = g̃x_N,   h_k = g̃u_k + B_kᵀ p_{k+1},   κ_k = −G_k⁻¹ h_k
p_k = g̃x_k + A_kᵀ p_{k+1} + H_kᵀ κ_k
Δu_k = K_k Δx_k + κ_k,   Δx_{k+1} = A_k Δx_k + B_k Δu_k
Δs = −r_p − (C Δx + D Δu),   Δλ = −(r_c + λ ∘ Δs) / s
```

**Mehrotra predictor-corrector.**
- The predictor uses r_c = s∘λ and gives the affine step length α_aff and μ_aff.
- The centring parameter is σ = (μ_aff/μ)³.
- The corrector uses r_c = s∘λ + Δs_aff∘Δλ_aff − σμ.
- The matrices of the recursion depend only on W, so the corrector reuses the predictor's
  factorisation and costs one more backward and forward pass.
- The step is α = min(1, 0.995 α_max) (fraction to the boundary).

**Start and stop.**
- Start: s = max(d − g, 1) and λ = 1. This is an infeasible start, so no phase 1 is needed.
- Stop when max |r_p| ≤ 1e-8, max |r_d| ≤ 1e-7 and μ ≤ 1e-9, or after 50 iterations.

**Cost.** Each iteration is O(N (n_x³ + n_u³ + m_k n_x²)), linear in the horizon. A dense
solver would be O(N³). For this MPC (N = 40, 280 variables, 560 inequalities) the solver needs
6–14 iterations per period.

**Memory.** Every vector is sized in `resize()`. The 2×2 Cholesky factors are stored as plain
matrices, because a default-constructed Eigen `LLT` object holds an uninitialised status field
that UBSan flags when it is copied. `solve()` and `Nmpc::compute()` never allocate, which
`test_no_alloc` checks.

**Verification.** `test_qp` compares unconstrained solutions with the dense closed form to
1e-8. On 20 random constrained problems it checks the KKT conditions of the result against
an independent dense formulation: primal feasibility, dual feasibility, stationarity and
complementarity.

## 8. Baseline: Regulated Pure Pursuit

[`pure_pursuit.cpp`](../src/pure_pursuit.cpp) follows the algorithm of the Nav2 controller [5]:

1. **Lookahead distance:** |v_odom| · 1.5 s, clamped to [0.3, 0.9] m.
2. **Carrot:** the first path point ahead of the robot at that distance (found by bisection),
   or the goal.
3. **Curvature:** κ = 2 y_r / d², where (x_r, y_r) is the carrot in the robot frame and d its
   distance.
4. **Curvature regulation:** if 1/|κ| < r_min, v ← v_max · (1/|κ|) / r_min, never below
   0.25 m/s.
5. **Approach regulation:** within d_approach of the goal, v ← v · remaining / d_approach,
   never below 0.05 m/s. It stops within 1 cm.
6. **Yaw rate:** ω = v κ.
7. **Velocity smoother:** like Nav2's separate smoother node, it clamps v and ω and limits
   their rates of change to a_max and α_max, each axis separately.

Nav2's defaults (desired_linear_vel 0.5 m/s, r_min 0.9 m, approach distance 0.6 m) are meant
for 0.5 m/s. For a fair comparison at 1 m/s, two values were scaled so that RPP respects the
same limits:

- **r_min = v_max² / a_lat = 1.25 m.** The regulation gives v = v_max · r / r_min, so
  v²/r = v_max² · r / r_min² ≤ a_lat for every r ≤ r_min. With 0.9 m, a 0.9 m curve would be
  driven at 1.11 m/s², 39 % over the limit. In these scenarios it reached 1.05 m/s² and drove
  a wheel into saturation for up to 7.5 s (figure eight).
- **d_approach = v_max² / a_max = 1.25 m**, so the linear approach ramp needs at most a_max.
  With 0.6 m, the robot overshot the goal by 11–22 cm and missed the 5 cm tolerance.

The regulation keeps ω = v/r = v_max / r_min = 0.8 rad/s on every tight curve, as the limits
figure in the README shows. This is why RPP is slow on the hairpin (0.36 m/s nominal,
against √(0.8 · 0.45) = 0.6 m/s allowed).

## 9. Simulation and metrics

**Plant** ([`plant.cpp`](../sim/src/plant.cpp)):
- Wheel setpoints come from the command with the nominal geometry and are clamped to
  ±1.2 m/s (motor saturation).
- Each wheel follows its setpoint with a first-order lag, τ = 80 ms.
- The right wheel's ground speed is scaled by 0.985.
- The pose is integrated with the midpoint heading at 1 ms steps.
- Localisation: true pose plus Gaussian noise (1 cm, 0.01 rad), heading wrapped to [−π, π).
- Odometry: nominal-geometry wheel velocities plus noise (0.01 m/s, 0.01 rad/s).
- Both controllers see the same noise sequence for a given seed (`--seed`).

**Loop** ([`runner.cpp`](../sim/src/runner.cpp)):
- 20 Hz; the command is held for the whole period.
- The goal is reached when the robot is within 5 cm of the end of the path and stopped:
  |v| < 0.01 m/s and |ω| < 0.05 rad/s.
- Timeout: 60 s.

**Metrics.** All errors use the true pose, projected with the same windowed search.
- RMS and max cross-track error: over all control periods from start to goal.
- Peak lateral acceleration: |v·ω| of the true motion.
- Saturation time: periods in which a wheel setpoint exceeded the motor limit.
- Compute time: wall-clock time of `compute()`.

## 10. Tuning

The weights were chosen on the four path-following scenarios. A sweep around the final values
(sum of times to goal over the four paths, mean RMS error, worst max error, and RMS of the
second difference of ω, a yaw-jerk proxy):

| Change from the final weights | Σ time [s] | mean RMS [cm] | max [cm] | yaw jerk [rad/s³] |
|---|---|---|---|---|
| final (accel 0.2) | 58.6 | 0.62 | 2.2 | 13.1 |
| accel 0.5 | 60.7 | 0.63 | 2.2 | 13.1 |
| accel 0.1 | 58.0 | 0.63 | 2.4 | 13.2 |
| lateral 80 (accel 0.1) | 58.2 | 0.59 | 2.4 | 17.8 |
| yaw rate 0.3 (accel 0.1) | 58.1 | 0.69 | 2.6 | 13.3 |

The results are flat around the chosen point. Lighter acceleration weights reach the goal
slightly sooner but let the error peaks grow. A heavier lateral weight lowers the RMS error a
little at the cost of 35 % more yaw jerk.

## References

1. M. Diehl, H. G. Bock, J. P. Schlöder, "A real-time iteration scheme for nonlinear
   optimization in optimal feedback control", *SIAM J. Control and Optimization*, 2005.
2. G. Pannocchia, J. B. Rawlings, "Disturbance models for offset-free model-predictive
   control", *AIChE Journal*, 2003.
3. C. V. Rao, S. J. Wright, J. B. Rawlings, "Application of interior-point methods to model
   predictive control", *J. Optimization Theory and Applications*, 1998.
4. S. Mehrotra, "On the implementation of a primal-dual interior point method", *SIAM J.
   Optimization*, 1992.
5. S. Macenski, S. Singh, F. Martín, J. Ginés, "Regulated pure pursuit for robot path
   tracking", *Autonomous Robots*, 2023.
