%workspace controller 
function tau = workspace_controller(q, qdot, x, xdot, x_des, xdot_des, xdotdot_des, Kp, Kd, p, Fext)
arguments
    q 
    qdot 
    x 
    xdot 
    x_des 
    xdot_des 
    xdotdot_des 
    Kp 
    Kd 
    p 
    Fext = zeros(4,1);
end
    M_til = M_til_fun(q);
    C_til = C_til_fun(q, qdot);
    G_til = G_til_fun(q);

    Ja = openManipulatorJacobian_a(q, p);
    
    F = M_til*(Kp*(x_des-x) + Kd*(xdot_des-xdot) + xdotdot_des) + C_til*xdot + G_til;
    % disp(F)
    tau = transpose(Ja)*(F-Fext) ;
end