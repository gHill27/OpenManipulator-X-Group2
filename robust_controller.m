function tau = robust_controller(q_des, q, qdot_des, qdot, qdotdot_des, Kp, Kd, rho, p)        
    M = M_fun(q, p);
    C = C_fun(q, qdot, p);
    G = G_fun(q, p);
    
    e = q_des - q;
    edot = qdot_des - qdot;
    z = [zeros(4,4); eye(4)]'*eye(8)*[e; edot];

    epsilon = 1e-4;
    if norm(z) > epsilon
        robust = rho*(z / norm(z));
    elseif norm(z) > 0
        robust = rho*(z / epsilon);
    else
        robust = zeros(4, 1);
    end

    y = qdotdot_des + Kd*edot + Kp*e + robust; 
    tau = M*y + G + C*qdot;
end
