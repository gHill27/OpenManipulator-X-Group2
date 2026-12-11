function tau = inverse_controller(q_des, q, qdot_des, qdot, qdotdot_des, Kp, Kd, p)
    M = M_fun(q, p);
    C = C_fun(q, qdot, p);
    G = G_fun(q, p);
    % Viscous friction: tau_visc = Fv*qdot
    

    tau = M*(Kp*(q_des-q) + Kd*(qdot_des-qdot) + qdotdot_des) + (G) + C*qdot;
end
