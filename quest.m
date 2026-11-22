function [q, lambda_max, C] = quest(b, r, w)
% QUEST: optimal attitude from vector observations (Shuster & Oh 1981).
%
%   [q, lambda_max, C] = quest(b, r, w)
%
%   b : 3xn unit vectors measured in the body frame
%   r : 3xn matching unit vectors in the inertial frame
%   w : 1xn positive weights (e.g. 1/sigma^2)
%
%   q          : scalar-first quaternion, same convention as quat2dcm (inertial -> body)
%   lambda_max : largest eigenvalue of Davenport's K matrix; the Wahba loss
%                of the solution is sum(w) - lambda_max
%   C          : attitude matrix, b ~ C*r
%
% Instead of solving the 4x4 eigenproblem, QUEST finds lambda_max as the root
% of the characteristic equation by Newton-Raphson, starting from sum(w).
% The quaternion then follows from the Gibbs-vector formula.
%
% That formula breaks down for rotations near 180 deg. To avoid it, the
% problem is also solved with the reference frame rotated by 180 deg about
% x, y and z (Shuster's method of sequential rotations), the best of the
% four is kept, and its rotation is undone.

    w  = w(:).';
    w0 = sum(w);

    % Solve in the original frame and in the three frames rotated by 180 deg,
    % and keep the one with the largest |gamma|. gamma equals a frame-independent
    % constant times q4^2, and the four q4 values are the four components of the
    % same quaternion, so one of them always has q4^2 >= 1/4.
    flips = {eye(3), diag([1 -1 -1]), diag([-1 1 -1]), diag([-1 -1 1])};
    best = -1;
    for k = 1:numel(flips)
        Rk = flips{k};
        [qs, lam, gamma] = quest_core(b, Rk*r, w, w0);
        if abs(gamma) > best
            best = abs(gamma); q_best = qs; lambda_max = lam; R_best = Rk;
        end
    end

    % Shuster's convention: q = [qv; q4], A = (q4^2 - qv'qv) I + 2 qv qv' - 2 q4 [qv x]
    qv = q_best(1:3); q4 = q_best(4);
    A  = (q4^2 - qv.'*qv)*eye(3) + 2*(qv*qv.') - 2*q4*skew(qv);

    C = A * R_best;       % undo the reference-frame rotation
    q = dcm2quat(C);      % convert to this repo's convention
end

function [q, lambda, gamma] = quest_core(b, r, w, w0)
    B     = b * diag(w) * r.';
    S     = B + B.';
    sigma = trace(B);
    Z     = [B(2,3)-B(3,2); B(3,1)-B(1,3); B(1,2)-B(2,1)];   % = sum w (b x r)

    kappa = trace(adjoint3(S));
    Delta = det(S);

    a = sigma^2 - kappa;
    bb = sigma^2 + Z.'*Z;
    c = Delta + Z.'*S*Z;
    d = Z.'*(S*S)*Z;

    % Characteristic equation of K: lambda^4 - (a+b) lambda^2 - c lambda + (a b + c sigma - d) = 0
    lambda = w0;
    for it = 1:50
        f  = lambda^4 - (a+bb)*lambda^2 - c*lambda + (a*bb + c*sigma - d);
        fp = 4*lambda^3 - 2*(a+bb)*lambda - c;
        step = f/fp;
        lambda = lambda - step;
        if abs(step) < 1e-15*w0, break; end
    end

    alpha = lambda^2 - sigma^2 + kappa;
    beta  = lambda - sigma;
    gamma = (lambda + sigma)*alpha - Delta;
    X     = (alpha*eye(3) + beta*S + S*S) * Z;

    q = [X; gamma] / norm([X; gamma]);
end

function M = adjoint3(S)
    % Adjugate of a 3x3 matrix (works when S is singular)
    M = [ S(2,2)*S(3,3)-S(2,3)*S(3,2), S(1,3)*S(3,2)-S(1,2)*S(3,3), S(1,2)*S(2,3)-S(1,3)*S(2,2);
          S(2,3)*S(3,1)-S(2,1)*S(3,3), S(1,1)*S(3,3)-S(1,3)*S(3,1), S(1,3)*S(2,1)-S(1,1)*S(2,3);
          S(2,1)*S(3,2)-S(2,2)*S(3,1), S(1,2)*S(3,1)-S(1,1)*S(3,2), S(1,1)*S(2,2)-S(1,2)*S(2,1) ];
end
