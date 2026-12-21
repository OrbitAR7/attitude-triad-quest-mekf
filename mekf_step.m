function [q, bias, P, innovation] = mekf_step(q, bias, P, gyro, meas, ref, sigma, Qk, dt)
% One predict/update step of the left-multiplicative MEKF with gyro bias.
%
%   q, bias, P : attitude quaternion, gyro bias estimate, 6x6 covariance
%   gyro       : measured body rate over the step [rad/s]
%   meas, ref  : 3x2 unit vectors (sun, magnetometer) in body and inertial frames
%   sigma      : 1x2 vector noise, 1-sigma [rad]
%   Qk         : 6x6 discrete process noise
%   innovation : norm of the stacked residual

    % === Prediction ===
    omega_hat = gyro - bias;                  % \hat{ω} = ω̃ - \hat{b}
    q_pred    = quat_propagate(q, omega_hat, dt);

    Phi = mekf_transition(omega_hat, dt);
    P = Phi*P*Phi' + Qk;
    P = 0.5*(P+P');   % symmetry guard

    % === Update with two unit vectors (difference residual) ===
    I3       = eye(3);
    C_pred   = quat2dcm(q_pred);
    vhat_sun = vnorm(C_pred*ref(:,1));
    vhat_mag = vnorm(C_pred*ref(:,2));

    y = [ (meas(:,1) - vhat_sun);
          (meas(:,2) - vhat_mag) ];
    innovation = norm(y);

    % For left-multiplicative error and diff residual: H = [ -[vhat×]  0 ]
    H = zeros(6,6);
    H(1:3,1:3) = -skew(vhat_sun);
    H(4:6,1:3) = -skew(vhat_mag);

    % Noise only in tangent plane: R = σ^2 (I - vhat vhat^T)
    Rsun = (sigma(1)^2)*(I3 - vhat_sun*vhat_sun.');
    Rmag = (sigma(2)^2)*(I3 - vhat_mag*vhat_mag.');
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
    q  = vnorm( quat_mult(dq, q_pred) );      % q <- dq ⊗ q_pred

    bias = bias + dbias;

    % Joseph-form covariance update
    I6 = eye(6);
    P  = (I6 - K*H)*P*(I6 - K*H)' + K*Rk*K';
    P  = 0.5*(P+P');
end
