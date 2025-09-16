function q = dcm2quat(C)
    % Returns [q0;q1;q2;q3], scalar-first, Hamilton; inertial -> body
    tr = trace(C);
    if tr > 0
        S = sqrt(tr + 1.0) * 2;  % 4*q0
        q0 = 0.25*S;
        q1 = (C(3,2) - C(2,3))/S;
        q2 = (C(1,3) - C(3,1))/S;
        q3 = (C(2,1) - C(1,2))/S;
    else
        if (C(1,1) > C(2,2)) && (C(1,1) > C(3,3))
            S = sqrt(1.0 + C(1,1) - C(2,2) - C(3,3)) * 2; % 4*q1
            q0 = (C(3,2) - C(2,3))/S;
            q1 = 0.25*S;
            q2 = (C(1,2) + C(2,1))/S;
            q3 = (C(1,3) + C(3,1))/S;
        elseif (C(2,2) > C(3,3))
            S = sqrt(1.0 + C(2,2) - C(1,1) - C(3,3)) * 2; % 4*q2
            q0 = (C(1,3) - C(3,1))/S;
            q1 = (C(1,2) + C(2,1))/S;
            q2 = 0.25*S;
            q3 = (C(2,3) + C(3,2))/S;
        else
            S = sqrt(1.0 + C(3,3) - C(1,1) - C(2,2)) * 2; % 4*q3
            q0 = (C(2,1) - C(1,2))/S;
            q1 = (C(1,3) + C(3,1))/S;
            q2 = (C(2,3) + C(3,2))/S;
            q3 = 0.25*S;
        end
    end
    q = [q0; q1; q2; q3];
    if q(1) < 0, q = -q; end
    q = vnorm(q);
end