% QUEST tests. Run with:  runtests('test_quest')
% Each %% section is one test. Random draws are seeded, so results repeat.

%% Noise-free vectors: QUEST recovers the true attitude
rng(10);
for trial = 1:200
    C_true = quat2dcm(vnorm(randn(4,1)));
    n = 2 + mod(trial, 4);                       % 2 to 5 vectors
    r = randn(3,n); r = r ./ vecnorm(r);
    b = C_true * r;
    w = 0.5 + rand(1,n);
    [~, lam, C] = quest(b, r, w);
    assert(norm(C - C_true) < 1e-10, 'trial %d: attitude error %g', trial, norm(C - C_true));
    assert(abs(lam - sum(w)) < 1e-10, 'trial %d: zero loss expected', trial);
end

%% Noisy vectors: QUEST and SVD give the same attitude
rng(11);
worst = 0;
for trial = 1:500
    C_true = quat2dcm(vnorm(randn(4,1)));
    n = 2 + mod(trial, 4);
    sig = 0.005 + 0.03*rand(1,n);                % rad
    r = randn(3,n); r = r ./ vecnorm(r);
    b = zeros(3,n);
    for i = 1:n
        b(:,i) = add_vector_noise(C_true * r(:,i), sig(i));
    end
    w = 1 ./ sig.^2;
    q_quest = quest(b, r, w);
    q_svd   = wahba_svd(b, r, w);
    qe = quat_mult([q_svd(1); -q_svd(2:4)], q_quest);
    worst = max(worst, 2*atan2(norm(qe(2:4)), abs(qe(1))));   % resolves below 1e-8 rad, unlike acos
end
fprintf('largest QUEST vs SVD difference: %.1e rad\n', worst);
assert(worst < 1e-10, 'QUEST and SVD differ by %g rad', worst);

%% Loss: sum(w) - lambda_max equals the Wahba loss of the solution
rng(12);
for trial = 1:100
    C_true = quat2dcm(vnorm(randn(4,1)));
    n = 3;
    r = randn(3,n); r = r ./ vecnorm(r);
    b = zeros(3,n);
    for i = 1:n
        b(:,i) = add_vector_noise(C_true * r(:,i), 0.02);
    end
    w = [1 2 3];
    [~, lam, C] = quest(b, r, w);
    loss = 0.5 * sum(w .* vecnorm(b - C*r).^2);
    assert(abs((sum(w) - lam) - loss) < 1e-9 * sum(w), 'trial %d: loss mismatch', trial);
end

%% Rotations near 180 deg (sequential rotations)
rng(13);
for axis_trial = 1:50
    a = vnorm(randn(3,1));
    ang = pi - 10^(-1 - 7*rand);                 % 0.1 rad to 1e-8 rad short of pi
    q_true = [cos(ang/2); sin(ang/2)*a];
    C_true = quat2dcm(q_true);
    r = randn(3,4); r = r ./ vecnorm(r);
    b = C_true * r;
    [~, ~, C] = quest(b, r, ones(1,4));
    assert(norm(C - C_true) < 1e-9, 'angle %.10f: error %g', ang, norm(C - C_true));
end

%% Exactly 180 deg about each axis
for k = 1:3
    e = zeros(3,1); e(k) = 1;
    C_true = quat2dcm([0; e]);
    r = eye(3) + 0.3; r = r ./ vecnorm(r);
    b = C_true * r;
    [~, ~, C] = quest(b, r, [1 1 1]);
    assert(norm(C - C_true) < 1e-12, 'axis %d: error %g', k, norm(C - C_true));
end
