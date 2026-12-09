function tau = inverse_controller(q_des, q, qdot_des, qdot, qdotdot_des, Kp, Kd, p, pf)
    M = M_fun(q, p);
    C = C_fun(q, qdot, p);
    G = G_fun(q, p);
    % Viscous friction: tau_visc = Fv*qdot
    if nargin >= 9 && ~isempty(pf)
        Fv = diag(pf(:));
    else
        Fv = zeros(4,4);
    end

    tau = M*(Kp*(q_des-q) + Kd*(qdot_des-qdot) + qdotdot_des) + (G) + C*qdot + Fv*qdot;
end
