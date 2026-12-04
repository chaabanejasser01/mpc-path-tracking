# MPC path tracking for a differential-drive robot

[![CI](https://github.com/chaabanejasser01/mpc-path-tracking/actions/workflows/ci.yml/badge.svg)](https://github.com/chaabanejasser01/mpc-path-tracking/actions/workflows/ci.yml)

A nonlinear model predictive controller (NMPC) that makes a differential-drive mobile robot
follow a planned path **quickly and precisely while staying within its physical limits**:
speed, acceleration, yaw rate, wheel speed and lateral acceleration. It is written in C++17 with
Eigen, including its own QP solver. It is compared in closed-loop simulation against Regulated
Pure Pursuit (RPP), the pure-pursuit controller of ROS 2 Nav2, re-implemented here from its
documented algorithm.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/hairpin_dark.png">
  <img alt="Hairpin turn: top view of both trajectories with one MPC prediction, cross-track error and speed along the path" src="docs/img/hairpin_light.png">
</picture>

## Highlights

- **About 7× more accurate than Regulated Pure Pursuit:** 0.5–0.7 cm RMS cross-track error
  against 3.3–5.3 cm on every test path, with a maximum error of 2.2 cm or less. It also
  reaches the goal 9–22 % sooner.
- **Limits are constraints, not heuristics:** lateral acceleration (load stability), wheel
  speeds, yaw rate and accelerations are hard constraints of the optimisation. The robot
  takes each curve at the fastest speed they allow, and it brakes in time because it sees the
  curve 2 s ahead.
- **Own real-time QP solver:** a primal-dual interior-point method (Mehrotra
  predictor-corrector) whose Newton steps are solved by a Riccati recursion, so the work grows
  linearly with the horizon. The median time is 0.29 ms per 50 ms control period, and a test
  checks that the control loop never allocates heap memory.
- **Exact derivatives:** the model Jacobians come from forward-mode automatic differentiation
  of the RK4 integrator, checked against finite differences.
- **Offset-free tracking:** a small Kalman filter estimates the curvature bias caused by
  unequal wheel radii, and the prediction model compensates for it. This removes the steady
  drift that a plain MPC (or RPP) shows on such a base.
- **Tested like production code:** unit tests and closed-loop tests on five scenarios that
  fail CI on any regression, GCC and Clang builds with `-Werror`, and sanitizer runs.

## Results

All numbers come from the simulator in this repository: a base with wheel-speed lag and
saturation, a right wheel 1.5 % smaller than nominal, and noisy localisation and odometry (see
[simulation](#simulation)). Both controllers run at 20 Hz with the same limits.
[`tests/test_closed_loop.cpp`](tests/test_closed_loop.cpp) fails CI if these results regress.

| Path | Time to goal [s] | RMS cross-track error [cm] | Max cross-track error [cm] | Peak lateral acceleration [m/s²] |
|---|---|---|---|---|
| Warehouse route, 15.5 m, turns of radius 0.6 m and 1.0 m | **19.0** / 20.9 | **0.62** / 4.57 | **1.6** / 12.7 | 0.77 / 0.79 |
| Hairpin, 7.4 m, U-turn of radius 0.45 m | **10.7** / 13.7 | **0.74** / 5.25 | **2.2** / 13.3 | 0.76 / 0.66 |
| Slalom, 7.9 m, S-bends of radius 1.0 m | **11.0** / 12.3 | **0.66** / 4.62 | **1.5** / 11.7 | 0.77 / 0.63 |
| Figure eight, 14.4 m, radius 1.0 m, crosses itself | **17.9** / 20.8 | **0.46** / 3.29 | **1.0** / 8.1 | 0.77 / 0.76 |

Each cell reads MPC / RPP. The lateral acceleration limit is 0.8 m/s². Both controllers stop
within the 5 cm goal tolerance on every path, and neither saturates a wheel motor.

**Starting 0.5 m off a straight path and turned 30° away**, the MPC is within 2 cm of the
path after 1.5 m (RPP: 2.7 m), overshoots by 3.8 cm (RPP: 10.5 cm) and reaches the goal in
10.5 s (RPP: 14.9 s).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/scenarios_dark.png">
  <img alt="Top views of the five scenarios with the MPC and RPP trajectories" src="docs/img/scenarios_light.png">
</picture>

### Where the difference comes from

1. **Pure pursuit cuts corners.** It steers toward a point 0.3–0.9 m ahead on the path, so it
   starts turning before a curve begins and straightens out before the curve ends. On the
   hairpin it runs 13 cm inside the curve, then 10 cm outside. A shorter lookahead reduces
   this but makes the robot oscillate. The MPC instead predicts the robot's motion 2 s ahead,
   and starts each turn exactly as early as its yaw acceleration requires.
2. **RPP's speed regulation is a rule of thumb.** On a curve of radius r below a set minimum
   r_min, it scales the speed by r / r_min. This caps the yaw rate at v_max / r_min, which is
   0.8 rad/s here. Physics allows v = √(a_lat · r), so on the 0.45 m hairpin RPP slows to about
   0.35 m/s where 0.6 m/s is within the limit. The MPC has the limits as constraints and
   drives each curve at the edge of the allowed region:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/limits_dark.png">
  <img alt="Commanded linear velocity and yaw rate of both controllers against the robot's limits" src="docs/img/limits_light.png">
</picture>

The baseline is tuned fairly. It uses Nav2's default parameters, except two values scaled to
this robot's 1 m/s cruise speed so that it respects the same limits:
- `regulated_linear_scaling_min_radius` = 1.25 m (default 0.9 m), for lateral acceleration.
  With the default it would exceed the limit by up to 39 % on curves of radius 0.9–1.25 m.
- `approach_velocity_scaling_dist` = 1.25 m (default 0.6 m), so the approach to the goal stays
  within the deceleration limit.

## How it works

```mermaid
flowchart LR
    LOC[localisation pose] --> X0[initial state]
    ODO[wheel odometry] --> KF[Kalman filter:<br/>curvature bias]
    X0 --> SIM[shift previous plan,<br/>simulate + linearise<br/>RK4 + autodiff]
    KF --> SIM
    PATH[path: lines + arcs] --> REF[project predicted poses<br/>onto the path]
    SIM --> REF
    REF --> QP[build QP:<br/>costs + constraints]
    QP --> IPM[interior-point solver<br/>Riccati recursion]
    IPM -->|new plan| SIM
    IPM -->|v, ω of the first step| CMD[velocity command]
```

Every control period (50 ms) the controller does the following:

1. **Shift and simulate.** The previous plan (40 steps, 2 s) is shifted by one step and
   simulated from the measured pose with the nonlinear model. The model is a unicycle whose
   speed v and yaw rate ω are states and whose inputs are the accelerations. Acceleration
   limits then become plain bounds on the inputs, and the commands stay smooth.
2. **Linearise.** Jacobians of the RK4 step come from forward-mode automatic differentiation.
   They are exact, with no finite differences.
3. **Reference.** Each predicted pose is projected onto the path. The search window moves
   forward along the path, so the projection stays on the right branch where the path crosses
   itself. The cost penalises:
   - lateral and heading error;
   - deviation from a speed reference: the cruise speed, capped by the fastest speed the
     limits allow on the local curvature and by a stopping profile at the goal;
   - the accelerations.
4. **Constraints.**
   - Speed and yaw rate: 0 ≤ v ≤ 1 m/s, |ω| ≤ 1.5 rad/s.
   - Accelerations: |a| ≤ 0.8 m/s², |α| ≤ 3 rad/s².
   - Wheel rim speeds: |v ± ω·b/2| ≤ 1.2 m/s.
   - Lateral acceleration: |v·ω| ≤ 0.8 m/s², linearised around the plan, with 3 % held back for
     model error.
5. **Solve one QP** (real-time iteration, 5 iterations on the first call) and send the speed and
   yaw rate of the first step. If the solver fails, the shifted previous plan is used.

**The QP solver** ([`src/qp_solver.cpp`](src/qp_solver.cpp)) is a primal-dual interior-point
method with Mehrotra's predictor-corrector. Its Newton systems have the structure of a
linear-quadratic control problem, so a Riccati recursion solves them in O(N) operations
instead of O(N³). One factorisation serves both the predictor and the corrector step. The
MPC's QP has 280 variables, 200 equality constraints and 560 inequality constraints, and
converges in 6–14 iterations (median 8). All memory is allocated once. A test replaces the
global `operator new` to check that `compute()` never allocates.

**Offset-free tracking.** A right wheel 1.5 % smaller than nominal makes the base turn
slightly when it is commanded to drive straight, and the wheel odometry cannot see it. A
two-state Kalman filter (heading, curvature bias β) predicts the heading from the odometry and
corrects it with the localisation. The MPC model then turns at ω + β·v. The estimate settles
on the true bias (−0.033 m⁻¹) within about 2 s.

| RMS cross-track error | Warehouse | Hairpin | Slalom | Figure eight |
|---|---|---|---|---|
| MPC | **0.62 cm** | **0.74 cm** | **0.66 cm** | **0.46 cm** |
| MPC without the bias estimate (`--controller mpc-nobias`) | 0.76 cm | 0.90 cm | 0.73 cm | 0.69 cm |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/timing_dark.png">
  <img alt="Histogram of MPC compute time per control period and of interior-point iterations" src="docs/img/timing_light.png">
</picture>

These times were measured in a cloud container (Intel Xeon at 2.1 GHz, one core, GCC 13 at
`-O3`) and include linearisation, QP construction and the solve. The first call starts from
rest and runs 5 iterations, so it takes up to 2.6 ms. The derivations and design decisions
are in [`docs/design.md`](docs/design.md).

## Simulation

- **Base:** each wheel speed loop is a first-order lag (80 ms), and the motors saturate at
  1.2 m/s rim speed. The right wheel is 1.5 % smaller than nominal. Integrated at 1 kHz.
- **Sensors:** localisation has 1 cm and 0.01 rad noise, with the heading wrapped to ±π like a
  real localisation output. Wheel odometry has 0.01 m/s and 0.01 rad/s noise. Both
  controllers see the same noise sequence.
- **Loop:** 20 Hz, with pose and odometry in and a velocity command out, the interface of a
  Nav2 controller plugin. A goal checker declares success when the robot has stopped within
  5 cm of the end of the path.
- **Baseline:** Regulated Pure Pursuit as in Nav2 (velocity-scaled lookahead of 0.3–0.9 m,
  curvature and approach regulation), followed by a velocity smoother. The smoother limits
  speed, yaw rate and accelerations on each axis separately.
- **Not modelled:** tyre slip, obstacles and localisation delay, so results on a real robot
  will differ.

## Run it

Requires CMake ≥ 3.16, a C++17 compiler, Eigen 3.3+ and GoogleTest (Linux, macOS or WSL).
Python 3 with matplotlib is only needed for the figures.

```bash
sudo apt install cmake g++ libeigen3-dev libgtest-dev   # Ubuntu / Debian
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure      # unit, closed-loop and no-allocation tests
./build/mpcsim --outdir out                     # every scenario, MPC and RPP
pip install matplotlib numpy
python3 tools/plot.py out out/img               # figures, light and dark
```

`mpcsim` takes these options:
- `--scenario warehouse|hairpin|slalom|figure8|offset_start|all`
- `--controller mpc|rpp|mpc-nobias|both`
- `--seed N` and `--no-noise`

It writes one CSV trace per run (pose, velocities, commands, errors, compute time) and the MPC
predictions, then prints a summary:

```text
scenario      ctrl goal  time_s   rms_cm   max_cm  final_cm    a_lat a_lat>_s    sat_s   mean_us    max_us
warehouse     MPC  yes    19.00     0.62     1.57      1.11    0.766     0.00     0.00     372.9    2236.5
warehouse     RPP  yes    20.90     4.57    12.75      0.77    0.790     0.00     0.00       2.3       9.1
hairpin       MPC  yes    10.70     0.74     2.15      1.44    0.762     0.00     0.00     278.5    1410.0
hairpin       RPP  yes    13.70     5.25    13.28      0.04    0.664     0.00     0.00       2.2       8.9
...
```

### Using the controller

```cpp
#include "mpc/nmpc.hpp"

mpc::Path path(0.0, 0.0, 0.0);            // start point and heading of the path
path.straight(4.0).arc(0.6, mpc::kPi / 2).straight(3.0);

mpc::NmpcConfig cfg;                      // horizon, limits, weights, bias filter
cfg.limits.a_lat_max = 0.8;
mpc::Nmpc controller(cfg, path);

controller.reset(pose, velocity);
while (running) {                         // every cfg.dt = 50 ms
    const mpc::VelocityCommand cmd = controller.compute(pose, odom);
    send_to_base(cmd.v, cmd.w);
}
```

Both controllers implement the same `PathTracker` interface
([`tracker.hpp`](include/mpc/tracker.hpp)), so they can be swapped in the simulator or behind
a ROS 2 node.

## Tests

| Test | What it checks |
|---|---|
| `test_model` | RK4 against exact circular motion, the curvature-bias term, autodiff Jacobians against finite differences |
| `test_path` | Arc length and continuity, projection onto lines and arcs (exact to 1e-9 m), branch selection on a figure eight |
| `test_qp` | Interior-point solutions against a dense solver and the KKT conditions, on random constrained problems |
| `test_nmpc` | On an ideal base: convergence and stop at the goal, steady speed on a circle at the lateral-acceleration limit, every prediction within the limits, figure-eight crossing, heading wrap at ±π, bias estimation |
| `test_closed_loop` | Every scenario on the simulated base: goal reached, limits respected, error bounds, MPC better than RPP. Also determinism, five noise seeds, and the bias-estimation ablation |
| `test_no_alloc` | No heap allocation in `compute()` after the first call, for both controllers |

CI builds with GCC and Clang using `-Werror`. It runs the tests under AddressSanitizer and
UndefinedBehaviorSanitizer, then runs the simulation and uploads the figures as an artifact.

## Repository layout

```text
include/mpc/   public headers: types, model, path, QP solver, NMPC, pure pursuit
src/           their implementation
sim/           simulated base, scenarios, closed-loop runner, mpcsim CLI
tests/         unit, closed-loop and no-allocation tests
tools/plot.py  figures from the simulation CSVs
docs/          design notes and figures
```
