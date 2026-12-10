function tau = admittance_controller (q_des, q, qdot_des, qdot, qdotdot_des, Kp, Kd, p, Ki, e_int)
    M = M_fun(q, p);  C = C_fun(q, qdot, p);  G = G_fun(q, p);
    Jdot = openManipulatorJacobian_adot;
    inner_loop = M_d*xdodot_des - D_d*(xdot - xdot_des) + K_d*(x-x_des) - M_d*Jdot*qdot;
    tau = M*(inv(J_p)*inv(M_d)*inner_loop) + C*qdot + G;
    end
