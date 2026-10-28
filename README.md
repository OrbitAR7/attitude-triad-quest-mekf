# Attitude Determination: TRIAD, SVD (Wahba) and MEKF

Compares three attitude estimators on a slow rotation about the body Z axis, measured by a sun sensor (0.01 rad noise), a magnetometer (0.02 rad) and a biased gyro:

- **TRIAD:** deterministic, from the two vectors at each epoch
- **SVD:** the optimal solution of Wahba's problem (Markley 1988), weighted by 1/σ². It gives the same attitude as QUEST; QUEST gets there through the characteristic equation instead of an SVD.
- **MEKF:** a multiplicative EKF with gyro-bias estimation. The attitude correction is applied as a left quaternion (q ← δq ⊗ q), the residual for each unit vector is y = v_meas − v̂ with H = −[v̂×], and the measurement noise is restricted to the tangent plane.

Quaternions are Hamilton, scalar-first; the DCM maps inertial → body.

## Quick Start
```matlab
>> main
```

**Files**
- `main.m` — TRIAD, SVD (Wahba), and the left-multiplicative MEKF.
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
MEKF t>=1s|     0.1665 |        0.0839 |          0.6020
```

The statistics skip the first sample, where every method still holds the shared initial guess (13° off). The MEKF row also skips the first second. TRIAD and SVD are nearly identical here: with only two vectors, the weighting changes little. The MEKF is about 5x better because it integrates the gyro between measurements.

![attitude error and bias](docs/attitude_errors.png)

Open issue: the Y-axis gyro-bias estimate converges by ~10 s but then drifts away from truth (≈ −0.08 vs. −0.115 deg/s at 50 s), while X and Z hold. I haven't tracked this down yet. Bias observability with a single-axis rotation and the bias random-walk tuning are the first things to check.

## Notes
- MEKF uses diff residual (y = v_meas - v_hat) with H = -[ v_hat_x ] and tangent-plane noise R = sigma^2 (I - v_hat v_hat^T).
- Tuning (if needed): bias RW sigma_b ≈ 2e-5 … 1e-4, initial bias cov P(4:6,4:6) ≈ 1e-4 … 1e-3.
