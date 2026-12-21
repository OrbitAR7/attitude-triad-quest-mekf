function Phi = mekf_transition(omega_hat, dt)
% State transition of the MEKF error state [dtheta; dbias] over one step.
%
% The attitude error is left-multiplied, q_true = dq(dtheta) (x) q_hat, and
% dbias = b_true - b_hat. With the body-rate kinematics of quat_propagate,
%     d(dtheta)/dt = -[omega_hat x] dtheta + dbias,    d(dbias)/dt = 0,
% so Phi_11 = exp(-[omega_hat x] dt) and Phi_12 = int_0^dt exp(-[omega_hat x] s) ds.

    Delta = omega_hat*dt;
    th    = norm(Delta);
    A     = skew(Delta);
    I3    = eye(3);

    if th > 1e-8
        T11 = I3 - (sin(th)/th)*A + ((1 - cos(th))/th^2)*(A*A);
        T12 = dt*( I3 - ((1 - cos(th))/th^2)*A + ((th - sin(th))/th^3)*(A*A) );
    else
        T11 = I3 - A + 0.5*(A*A);
        T12 = dt*( I3 - 0.5*A + (1/6)*(A*A) );
    end

    Phi = eye(6);
    Phi(1:3,1:3) = T11;
    Phi(1:3,4:6) = T12;
end
