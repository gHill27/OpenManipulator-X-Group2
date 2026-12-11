function [pdot_c, p_c] = admittance_controller (sample_time, K_des, D_d, M_d, x_des, pdot_c, p_c, Fext)

    pdotdot_c = M_d\(Fext-D_d*pdot_c - K_des*(p_c-x_des(1:3,:)));
    pdot_c = pdot_c + sample_time*pdotdot_c;
    p_c = p_c + sample_time*pdot_c;
end