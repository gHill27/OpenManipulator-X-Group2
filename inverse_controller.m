function tau = inverse_controller(q_des, q, qdot_des, qdot, qdotdot_des, Kp, Kd, p, pf)
    % addpath("generated_dynamics");
    % 
    % R = load('identification_result.mat');
    % x_opt_vec = R.x_opt_vec(:);
    % 
    % p = [R.p(1:6); ...
    %      x_opt_vec(1); x_opt_vec(2); x_opt_vec(3); x_opt_vec(4); ...
    %      x_opt_vec(5); x_opt_vec(6); x_opt_vec(7); ...
    %      x_opt_vec(8); x_opt_vec(9); x_opt_vec(10); ...
    %      x_opt_vec(11); x_opt_vec(12); x_opt_vec(13); ...
    %      x_opt_vec(14); x_opt_vec(15); x_opt_vec(16); ...
    %      R.id_info.g];
        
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
    %tau = G
end
