%% Attitude Determination: TRIAD vs SVD and QUEST (optimal Wahba solutions) vs MEKF
% Minimal, consistent, scalar-first quaternions [q0; q1; q2; q3]
clear; close all; clc;
rng(1);   % reproducible noise

%% Simulation parameters
dt    = 0.1;           % [s]
t_end = 50;            % [s]
t     = 0:dt:t_end;
N     = numel(t);

% Sensor noise levels (1-sigma)
sun_noise  = 0.01;       % [rad] small-angle noise for unit vector
mag_noise  = 0.02;       % [rad]
gyro_noise = 1e-3;       % [rad/s] white noise on gyro
gyro_bias  = [0.002; -0.002; 0.001]; % [rad/s] constant bias (truth)

%% True attitude trajectory (slow rotation about Z)
omega_true  = [0; 0; 0.05];          % [rad/s]
q_true      = zeros(4, N);
q_true(:,1) = [1; 0; 0; 0];          % scalar-first

for k = 2:N
    q_true(:,k) = quat_propagate(q_true(:,k-1), omega_true, dt);
end

%% Reference unit vectors in inertial frame (non-collinear)
sun_ref = vnorm([1;   0.5; 0.2]);
mag_ref = vnorm([0.3; -0.4; 0.9]);

%% Generate synthetic measurements (body-frame)
sun_meas  = zeros(3, N);
mag_meas  = zeros(3, N);
gyro_meas = zeros(3, N);

for k = 1:N
    C_true = quat2dcm(q_true(:,k));   % inertial -> body
    sun_b  = C_true * sun_ref;        % body-frame truth
    mag_b  = C_true * mag_ref;

    % Add small-angle noise as a rotation about random axis
    sun_meas(:,k) = add_vector_noise(sun_b, sun_noise);
    mag_meas(:,k) = add_vector_noise(mag_b, mag_noise);

    % Gyro = true rate + bias + white noise
    gyro_meas(:,k) = omega_true + gyro_bias + gyro_noise*randn(3,1);
end

%% Initialize estimates
q_triad = zeros(4, N);
q_svd   = zeros(4, N);
q_quest = zeros(4, N);
q_mekf  = zeros(4, N);

q0 = vnorm([0.99; 0.1; 0.05; 0.03]);  % same initial guess for all
q_triad(:,1) = q0;
q_svd(:,1)   = q0;
q_quest(:,1) = q0;
q_mekf(:,1)  = q0;

% MEKF state: δx = [δθ; δb]
P = blkdiag(1e-2*eye(3), 1e-4*eye(3));  % initial covariance (attitude, bias)

% Discrete process noise 
sigma_w = gyro_noise;   
sigma_b = 2e-5;         % bias RW 
Qk = blkdiag( (sigma_w^2)*dt*eye(3),  (sigma_b^2)*dt*eye(3) );

bias_est = zeros(3,1);
bias_est_history = zeros(3, N);
bias_est_history(:,1) = bias_est;

innovation_history = zeros(1, N);

%% Main loop
for k = 2:N
    %--------------------------------------------------------------
    % TRIAD (deterministic, 2 vectors)
    %--------------------------------------------------------------
    b1 = vnorm(sun_meas(:,k));  b2 = vnorm(mag_meas(:,k));
    r1 = sun_ref;               r2 = mag_ref;

    s1b = b1;
    s2b = vnorm(cross(b1, b2));
    s3b = cross(s1b, s2b);
    Mb  = [s1b, s2b, s3b];

    s1r = r1;
    s2r = vnorm(cross(r1, r2));
    s3r = cross(s1r, s2r);
    Mr  = [s1r, s2r, s3r];

    C_triad      = Mb * Mr';       % inertial -> body
    q_triad(:,k) = dcm2quat(C_triad);

    %--------------------------------------------------------------
    % Wahba's problem, weighted by 1/sigma^2: SVD (Markley 1988) and QUEST
    % (Shuster & Oh 1981) should give the same attitude
    %--------------------------------------------------------------
    w = [1/sun_noise^2, 1/mag_noise^2];
    q_svd(:,k)   = wahba_svd([b1, b2], [r1, r2], w);
    q_quest(:,k) = quest([b1, b2], [r1, r2], w);

    %--------------------------------------------------------------
    % MEKF (left-multiplicative, difference residual, tangent-plane R)
    %--------------------------------------------------------------

    % === Prediction ===
    omega_hat = gyro_meas(:,k-1) - bias_est;     % \hat{ω} = ω̃ - \hat{b}
    q_pred    = quat_propagate(q_mekf(:,k-1), omega_hat, dt);

    % Linearized error dynamics δx=[δθ;δb]:
    % F = [ -[ω̂×]  -I ; 0  0 ]
    F = zeros(6,6);
    F(1:3,1:3) = -skew(omega_hat);
    F(1:3,4:6) = -eye(3);

    % Discretize Φ with Rodrigues-based block (stable for this rate)
    Delta = omega_hat*dt;
    th    = norm(Delta);
    A     = skew(Delta);
    I3    = eye(3);

    if th > 1e-8
        T11 = I3 - (sin(th)/th)*A + ((1 - cos(th))/th^2)*(A*A);
        T12 = -dt*( I3 - ((1 - cos(th))/th^2)*A + ((th - sin(th))/th^3)*(A*A) );
    else
        T11 = I3 - A + 0.5*(A*A);
        T12 = -dt*( I3 - 0.5*A + (1/6)*(A*A) );
    end
    
    Phi = eye(6);
    Phi(1:3,1:3) = T11;
    Phi(1:3,4:6) = T12;

    P = Phi*P*Phi' + Qk;
    P = 0.5*(P+P');   % symmetry guard

    % === Update with two unit vectors (difference residual) ===
    C_pred   = quat2dcm(q_pred);
    vhat_sun = vnorm(C_pred*sun_ref);
    vhat_mag = vnorm(C_pred*mag_ref);

    y = [ (sun_meas(:,k) - vhat_sun);
          (mag_meas(:,k) - vhat_mag) ];
    innovation_history(k) = norm(y);

    % For left-multiplicative error and diff residual: H = [ -[vhat×]  0 ]
    H = zeros(6,6);
    H(1:3,1:3) = -skew(vhat_sun);
    H(4:6,1:3) = -skew(vhat_mag);

    % Noise only in tangent plane: R = σ^2 (I - vhat vhat^T)
    Rsun = (sun_noise^2)*(I3 - vhat_sun*vhat_sun.');
    Rmag = (mag_noise^2)*(I3 - vhat_mag*vhat_mag.');
    Rk   = blkdiag(Rsun, Rmag) + 1e-12*eye(6);  

    S = H*P*H' + Rk;
    if cond(S) < 1e8
        K = (P*H')/S;
    else
        K = P*H'*pinv(S);
    end

    dx     = K*y;
    dtheta = dx(1:3);
    dbias  = dx(4:6);

    % Small-angle quaternion for correction (left injection)
    dq = [1; 0.5*dtheta];
    q_mekf(:,k) = vnorm( quat_mult(dq, q_pred) );   % q <- dq ⊗ q_pred

    bias_est = bias_est + dbias;
    bias_est_history(:,k) = bias_est;

    % Joseph-form covariance update
    I6 = eye(6);
    P  = (I6 - K*H)*P*(I6 - K*H)' + K*Rk*K';
    P  = 0.5*(P+P');
end

%% Error metrics (rad -> deg)
err_triad = zeros(1,N);
err_svd   = zeros(1,N);
err_quest = zeros(1,N);
err_mekf  = zeros(1,N);
quest_vs_svd = zeros(1,N);
for k = 1:N
    err_triad(k) = quat_err_angle(q_true(:,k), q_triad(:,k));
    err_svd(k)   = quat_err_angle(q_true(:,k), q_svd(:,k));
    err_quest(k) = quat_err_angle(q_true(:,k), q_quest(:,k));
    err_mekf(k)  = quat_err_angle(q_true(:,k), q_mekf(:,k));
    % atan2 form: quat_err_angle uses acos, which cannot resolve below ~1e-8 rad
    qe = quat_mult([q_svd(1,k); -q_svd(2:4,k)], q_quest(:,k));
    quest_vs_svd(k) = 2*atan2(norm(qe(2:4)), abs(qe(1)));
end

%% Convergence check
threshold = 0.75; % deg
conv_idx_mekf = find(err_mekf*180/pi < threshold, 1);
if ~isempty(conv_idx_mekf)
    fprintf('MEKF convergence time (< %.2f deg): %.2f s\n', threshold, t(conv_idx_mekf));
else
    fprintf('MEKF did not converge to < %.2f deg\n', threshold);
end

%% Plots
figure('Position',[100 100 900 700]);
subplot(2,1,1);
plot(t, err_triad*180/pi, 'r-', 'LineWidth', 1.5); hold on;
plot(t, err_svd*180/pi,   'b-', 'LineWidth', 1.5);
plot(t, err_quest*180/pi, 'c--', 'LineWidth', 1.5);
plot(t, err_mekf*180/pi,  'g-', 'LineWidth', 2.0);
xlabel('Time [s]'); ylabel('Attitude Error [deg]');
title('Attitude Determination: TRIAD vs SVD vs QUEST vs MEKF');
legend('TRIAD','SVD (Wahba)','QUEST','MEKF','Location','best'); grid on;

subplot(2,1,2);
colors = lines(3);
for i = 1:3
    plot(t, ones(N,1)*gyro_bias(i)*180/pi, '--', 'Color', colors(i,:), 'LineWidth', 1.5); hold on;
end
for i = 1:3
    plot(t, bias_est_history(i,:)*180/pi, '-', 'Color', colors(i,:), 'LineWidth', 2);
end
xlabel('Time [s]'); ylabel('Gyro Bias [deg/s]');
title('MEKF Gyro Bias Estimation');
legend('True X','True Y','True Z','Est X','Est Y','Est Z','Location','best'); grid on;

figure('Position',[100 100 900 350]);
plot(t, innovation_history, 'LineWidth', 1.5);
xlabel('Time [s]'); ylabel('Innovation Norm'); grid on;
title('MEKF Innovation History');

%% Performance Summary
% Statistics skip k = 1, where every method still holds the shared initial guess.
% The MEKF row also skips its first second of convergence.
idx  = 2:N;
idxm = find(t >= 1.0);
fprintf('\n=== Performance Summary ===\n');
fprintf('Algorithm | RMSE [deg] | Std Dev [deg] | Max Error [deg]\n');
fprintf('----------|------------|---------------|----------------\n');
fprintf('TRIAD     | %10.4f | %13.4f | %15.4f\n', ...
    sqrt(mean(err_triad(idx).^2))*180/pi, std(err_triad(idx))*180/pi, max(err_triad(idx))*180/pi);
fprintf('SVD       | %10.4f | %13.4f | %15.4f\n', ...
    sqrt(mean(err_svd(idx).^2))*180/pi, std(err_svd(idx))*180/pi, max(err_svd(idx))*180/pi);
fprintf('QUEST     | %10.4f | %13.4f | %15.4f\n', ...
    sqrt(mean(err_quest(idx).^2))*180/pi, std(err_quest(idx))*180/pi, max(err_quest(idx))*180/pi);
fprintf('MEKF t>=1s| %10.4f | %13.4f | %15.4f\n', ...
    sqrt(mean(err_mekf(idxm).^2))*180/pi, std(err_mekf(idxm))*180/pi, max(err_mekf(idxm))*180/pi);
fprintf('\nLargest QUEST vs SVD difference: %.2e deg\n', max(quest_vs_svd(idx))*180/pi);
