function q_new = quat_propagate(q, omega, dt)
    % Attitude after dt at a constant body rate omega [rad/s], scalar-first.
    % With C = quat2dcm(q) taken as inertial -> body, Cdot = -[omega x] C,
    % which for the quaternion is qdot = -1/2 omega (x) q. The exact solution
    % for constant omega is a left multiplication.
    w = norm(omega);
    if w > 0
        half = 0.5*w*dt;
        dq = [cos(half); -sin(half)*omega/w];
    else
        dq = [1; 0; 0; 0];
    end
    q_new = quat_mult(dq, q);
end
