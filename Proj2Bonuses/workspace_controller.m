%workspace controller 
function tau = workspace_controller(q, qdot, x, xdot, x_des, xdot_des, xdotdot_des, Kp, Kd, Ja, p)
M_til = M_til_fun(q, p);
C_til = C_til_fun(q, qdot, p);
G_til = G_til_fun(q, p);

F = M_til*(Kp*(x_des-x) +Kd(xdot_des-xdot) + xdotdot_des) + C_til*xdot + G_til;
tau = transpose(Ja)*F;
end