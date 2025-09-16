function ang = quat_err_angle(q_true, q_est)
    % angle between attitudes (always <= pi)
    q_err = quat_mult([q_true(1); -q_true(2:4)], q_est);
    c = max(-1,min(1,q_err(1)));
    ang = 2*acos(abs(c));
end