%% System Dynamics (Workspace) Generator
addpath('../generated_dynamics');
R =load('../Identification/identification_result.mat');
p = [R.p(1:6); ...
     R.x_opt_vec(1); R.x_opt_vec(2); R.x_opt_vec(3); R.x_opt_vec(4); ...
     R.x_opt_vec(5); R.x_opt_vec(6); R.x_opt_vec(7); ...
     R.x_opt_vec(8); R.x_opt_vec(9); R.x_opt_vec(10); ...
     R.x_opt_vec(11); R.x_opt_vec(12); R.x_opt_vec(13); ...
     R.x_opt_vec(14); R.x_opt_vec(15); R.x_opt_vec(16); ...
     R.id_info.g];
% Makes matlabfunctions of M_tilde, C_tilde, N_tilde
syms q1 q2 q3 q4 qdot1 qdot2 qdot3 qdot4
%symbolioc q qdot
q = [q1; q2; q3; q4];
qdot = [qdot1; qdot2; qdot3; qdot4];


J_a = simplify(openManipulatorJacobian_a(q,p(:,1)));
Jdot_a = simplify(openManipulatorJacobian_adot(q,qdot,p(:,1)));
detJ = simplify(det(J_a));
Ji   = simplify(adjoint(J_a) / detJ);   % analytic inverse

M = simplify(M_fun(q, p));
C = C_fun(q, qdot, p);
G = G_fun(q, p);

g_til = simplify(transpose(pinv(J_a))*G);
c_til = simplify(transpose(pinv(J_a))*M*pinv(Jdot_a) + transpose(pinv(J_a))*C*pinv(J_a)); %potentially incorrect check
m_til = simplify(transpose(Ji) * M * Ji);


matlabFunction(g_til, "File", "G_til_fun", "Vars",{q});
matlabFunction(c_til, "File", "C_til_fun", "Vars",{q, qdot});
matlabFunction(m_til,"File", "M_til_fun", "Vars",{q});