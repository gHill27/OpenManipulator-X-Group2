function tau = robust_controller(q_des, q, qdot_des, qdot, qdotdot_des, Kp, Kd, rho, p)        
    M = M_fun(q, p);
    C = C_fun(q, qdot, p);
    G = G_fun(q, p);
    
    e = q_des - q;
    edot = qdot_des - qdot;
    z = [zeros(4,4); eye(4)]'*eye(8)*[e; edot];

    y = qdotdot_des + Kd*edot + Kp*e + rho*(z/norm(z)); 
    tau = M*y + G + C*qdot;
end
