function v_noisy = add_vector_noise(v, sigma)
    % Small-angle random rotation about random axis, then renormalize
    if sigma == 0, v_noisy = v; return; end
    a   = randn(3,1); a = a/norm(a);
    ang = sigma * randn();      % rad
    K   = skew(a);
    R   = eye(3) + sin(ang)*K + (1-cos(ang))*(K*K);
    v_noisy = vnorm(R*v);
end
