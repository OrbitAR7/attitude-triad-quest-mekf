function [q, C] = wahba_svd(b, r, w)
% Optimal solution of Wahba's problem by SVD (Markley 1988).
%
%   b : 3xn body-frame unit vectors, r : 3xn inertial unit vectors, w : 1xn weights
%   q : scalar-first quaternion (inertial -> body), C : attitude matrix, b ~ C*r

    w = w(:).';
    B = b * diag(w) * r.';
    [U, ~, V] = svd(B);
    C = U * diag([1, 1, det(U)*det(V)]) * V.';
    q = dcm2quat(C);
end
