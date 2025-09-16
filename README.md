# Attitude Determination — TRIAD · QUEST · MEKF (Left-Multiplicative)

Compares TRIAD, QUEST (SVD), and a **left-multiplicative MEKF with gyro-bias** *(apply small-angle correction as a left quaternion: q ← δq ⊗ q; unit-vector residual y = v_meas − v̂ with H = −[v̂×])* on a simple Z-axis rotation scenario. Quaternions are Hamilton, scalar-first; DCM maps inertial → body.

## Quick Start
```matlab
>> main.m
```

**Files**
- `main.m` — TRIAD, QUEST (SVD), and **left-multiplicative MEKF**.
- `vnorm.m` — Safe vector/quaternion normalization.
- `skew.m` — Skew-symmetric matrix [·×].
- `add_vector_noise.m` — Small-angle rotation noise for unit vectors.
- `quat2dcm.m` — Quaternion → DCM (inertial → body).
- `dcm2quat.m` — DCM → quaternion (Hamilton, scalar-first).
- `quat_propagate.m` — Quaternion kinematics with gyro input.
- `quat_mult.m` — Hamilton quaternion product.
- `quat_err_angle.m` — Attitude error angle.

## Result (example)
```
MEKF convergence time (< 0.75 deg): 0.10 s

Algorithm | RMSE [deg] | Std Dev [deg] | Max Error [deg]
TRIAD     | 0.9685     | 0.6439        | 13.3384
QUEST     | 0.9579     | 0.6420        | 13.3384
MEKF      | 0.4383     | 0.4218        | 13.3384
```

![IMG](https://github.com/user-attachments/assets/da6625cb-d564-419a-86d3-e5d763afd9c9)


## Notes
- MEKF uses diff residual (y = v_meas - v_hat) with H = -[ v_hat_x ] and tangent-plane noise R = sigma^2 (I - v_hat v_hat^T).
- Tuning (if needed): bias RW sigma_b ≈ 2e-5 … 1e-4, initial bias cov P(4:6,4:6) ≈ 1e-4 … 1e-3.
