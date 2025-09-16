function q_new = quat_propagate(q, omega, dt)
    % q_dot = 0.5 * Omega(omega) * q, scalar-first
    Omega = [ 0,        -omega';
              omega,    -skew(omega) ];
    q_new = vnorm( (eye(4) + 0.5*dt*Omega) * q );
end