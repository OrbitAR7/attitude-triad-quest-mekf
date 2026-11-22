# Attitude Determination: TRIAD, SVD, QUEST and MEKF

Compares four attitude estimators on a slow rotation about the body Z axis, measured by a sun sensor (0.01 rad noise), a magnetometer (0.02 rad) and a biased gyro:

- **TRIAD:** deterministic, from the two vectors at each epoch
- **SVD:** the optimal solution of Wahba's problem (Markley 1988), weighted by 1/σ².
- **QUEST:** the same optimal solution, found the way Shuster & Oh (1981) did it: Newton-Raphson on the characteristic equation of Davenport's K matrix for λ_max, then the quaternion from the Gibbs-vector formula. Near 180° that formula breaks down, so `quest.m` also solves the problem with the reference frame rotated 180° about x, y and z (method of sequential rotations) and keeps the best-conditioned result.
- **MEKF:** a multiplicative EKF with gyro-bias estimation. The attitude correction is applied as a left quaternion (q ← δq ⊗ q), the residual for each unit vector is y = v_meas − v̂ with H = −[v̂×], and the measurement noise is restricted to the tangent plane.

Quaternions are Hamilton, scalar-first; the DCM maps inertial → body.

## Quick Start
```matlab
>> main                    % simulation, table and plots
>> runtests('test_quest')  % QUEST checks
```

**Files**
- `main.m` — TRIAD, SVD, QUEST and the left-multiplicative MEKF.
- `quest.m` — QUEST with sequential rotations.
- `wahba_svd.m` — SVD solution of Wahba's problem.
- `test_quest.m` — QUEST tests (see below).
- `vnorm.m` — Safe vector/quaternion normalization.
- `skew.m` — Skew-symmetric matrix [·×].
- `add_vector_noise.m` — Small-angle rotation noise for unit vectors.
- `quat2dcm.m` — Quaternion → DCM (inertial → body).
- `dcm2quat.m` — DCM → quaternion (Hamilton, scalar-first).
- `quat_propagate.m` — Quaternion kinematics with gyro input.
- `quat_mult.m` — Hamilton quaternion product.
- `quat_err_angle.m` — Attitude error angle.

## Results

`rng(1)`, 50 s at 10 Hz (MATLAB R2025b):

```
MEKF convergence time (< 0.75 deg): 0.10 s

Algorithm | RMSE [deg] | Std Dev [deg] | Max Error [deg]
TRIAD     |     0.8122 |        0.4630 |          2.5905
SVD       |     0.7966 |        0.4561 |          2.4786
QUEST     |     0.7966 |        0.4561 |          2.4786
MEKF t>=1s|     0.1665 |        0.0839 |          0.6020
```

QUEST and SVD agree to 9e-14 deg at every epoch. The statistics skip the first sample, where every method still holds the shared initial guess (13° off). The MEKF row also skips the first second. TRIAD and the optimal solutions are nearly identical here: with only two vectors, the weighting changes little. The MEKF is about 5x better because it integrates the gyro between measurements.

![attitude error and bias](docs/attitude_errors.png)

Open issue: the Y-axis gyro-bias estimate converges by ~10 s but then drifts away from truth (≈ −0.08 vs. −0.115 deg/s at 50 s), while X and Z hold. I haven't tracked this down yet. Bias observability with a single-axis rotation and the bias random-walk tuning are the first things to check.

## QUEST tests

`runtests('test_quest')` runs five checks (all pass on R2025b):

- **Noise-free vectors** (200 random attitudes, 2 to 5 vectors): recovers the true attitude to 1e-10, with zero loss.
- **Noisy vectors** (500 trials): matches the SVD solution to within 3.9e-12 rad.
- **Loss:** sum(w) − λ_max equals the Wahba loss of the returned attitude.
- **Near 180°** (50 rotations from 0.1 rad to 1e-8 rad short of π): still accurate to 1e-9.
- **Exactly 180°** about each axis, where the plain Gibbs-vector formula gives 0/0.

## Notes
- MEKF uses diff residual (y = v_meas - v_hat) with H = -[ v_hat_x ] and tangent-plane noise R = sigma^2 (I - v_hat v_hat^T).
- Tuning (if needed): bias RW sigma_b ≈ 2e-5 … 1e-4, initial bias cov P(4:6,4:6) ≈ 1e-4 … 1e-3.

## References
- M. D. Shuster and S. D. Oh, "Three-axis attitude determination from vector observations," *J. Guidance and Control* 4(1), 1981.
- F. L. Markley, "Attitude determination using vector observations and the singular value decomposition," *J. Astronautical Sciences* 36(3), 1988.
