% Kinematics and MEKF tests. Run with:  runtests('test_mekf')
function tests = test_mekf
    tests = functiontests(localfunctions);
end

function testConstantBodyRate(testCase)
    % A constant body rate gives C(t) = expm(-[omega x] t) C(0)
    rng(20);
    q     = vnorm(randn(4,1));
    C0    = quat2dcm(q);
    omega = [0.3; -0.2; 0.5];
    dt    = 0.1;
    for k = 1:200
        q = quat_propagate(q, omega, dt);
        verifyEqual(testCase, quat2dcm(q), expm(-skew(omega)*k*dt)*C0, 'AbsTol', 1e-12);
    end
end

function testTransitionMatchesFiniteDifference(testCase)
    % Perturb attitude and bias, propagate truth and estimate with the same
    % gyro reading, and difference the resulting attitude error
    rng(21);
    q_hat     = vnorm(randn(4,1));
    omega_hat = [0.7; -0.4; 0.9];
    dt        = 0.5;
    h         = 1e-6;

    Phi_fd = zeros(3,6);
    for i = 1:6
        dx = zeros(6,1); dx(i) = h;
        Phi_fd(:,i) = (propagated_error(q_hat, omega_hat, dx, dt) - ...
                       propagated_error(q_hat, omega_hat, -dx, dt)) / (2*h);
    end

    Phi = mekf_transition(omega_hat, dt);
    verifyEqual(testCase, Phi(1:3,:), Phi_fd, 'AbsTol', 1e-8);
    verifyEqual(testCase, Phi(4:6,:), [zeros(3) eye(3)]);
end

function testBiasConverges(testCase)
    % Rotation about Z and about a tilted axis, five noise seeds each
    rates = [0 0 0.05; 0.04 -0.03 0.02].';
    for omega = rates
        for seed = 1:5
            rms_bias = bias_rms(omega, seed);
            verifyLessThan(testCase, rms_bias, 0.02, ...
                sprintf('rate [%g %g %g], seed %d', omega, seed));
        end
    end
end

function e = propagated_error(q_hat, omega_hat, dx, dt)
    dtheta = dx(1:3); dbias = dx(4:6);
    a = norm(dtheta);
    dq = [1; 0; 0; 0];
    if a > 0, dq = [cos(a/2); sin(a/2)*dtheta/a]; end

    q_true = quat_propagate(quat_mult(dq, q_hat), omega_hat - dbias, dt);
    q_est  = quat_propagate(q_hat, omega_hat, dt);

    qe = quat_mult(q_true, [q_est(1); -q_est(2:4)]);   % left error
    v  = norm(qe(2:4));
    e  = zeros(3,1);
    if v > 0, e = 2*atan2(v, qe(1))*qe(2:4)/v; end
end

function r = bias_rms(omega, seed)
    % RMS norm of the bias error after 10 s [deg/s], sensors as in main.m
    rng(seed);
    dt = 0.1; t = 0:dt:50; N = numel(t);
    sigma = [0.01, 0.02]; gyro_noise = 1e-3;
    gyro_bias = [0.002; -0.002; 0.001];
    ref = [vnorm([1; 0.5; 0.2]), vnorm([0.3; -0.4; 0.9])];

    q_true = [1; 0; 0; 0];
    q      = vnorm([0.99; 0.1; 0.05; 0.03]);
    bias   = zeros(3,1);
    P      = blkdiag(1e-2*eye(3), 1e-4*eye(3));
    Qk     = blkdiag(gyro_noise^2*dt*eye(3), (2e-5)^2*dt*eye(3));

    err = zeros(1,N);
    for k = 2:N
        gyro   = omega + gyro_bias + gyro_noise*randn(3,1);
        q_true = quat_propagate(q_true, omega, dt);
        C      = quat2dcm(q_true);
        meas   = [add_vector_noise(C*ref(:,1), sigma(1)), ...
                  add_vector_noise(C*ref(:,2), sigma(2))];
        [q, bias, P] = mekf_step(q, bias, P, gyro, meas, ref, sigma, Qk, dt);
        err(k) = norm(bias - gyro_bias);
    end
    r = sqrt(mean(err(t > 10).^2))*180/pi;
end
