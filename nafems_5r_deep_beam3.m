clear; clc;
beam1('beam1in', 1);

%% 1. Model & System Matrices
L = 10.0; b = 2.0; h = 2.0; E = 200e9; nu = 0.3; rho = 8000;
alpha = 5.36; beta = 7.46e-5; qy = 1e6;
A = b*h; Iz = b*h^3/12; Iy = h*b^3/12; J = 0.140577*b^4; ky = 5/6; kz = 5/6;

nElt = 20; nNode = nElt + 1;
model.Node = [(1:nNode)', zeros(nNode, 3), linspace(0, L, nNode)', zeros(nNode, 2)];
elt = zeros(nElt, 12);
for ie = 1:nElt
  elt(ie, 1:8) = [ie, ie+1, 100, 200, 0, 0, 1, ie];
end
model.Elt = [Inf abs('beam1') 0 zeros(1, 5); elt];
model.pl  = [100, fe_mat('m_elastic', 'SI', 1), E, nu, rho];
model.il  = [200, fe_mat('p_beam', 'SI', 1), J, Iz, Iy, A, ky, kz];

model = fe_case(model, 'FixDof', 'Pin_x0',    [1.01; 1.02; 1.03; 1.04]);
model = fe_case(model, 'FixDof', 'Roller_xL', [nNode + 0.02; nNode + 0.03]);

[Case, model.DOF] = fe_case(model, 'gett');
model  = fe_mknl(model, '-NoT');
M_full = model.K{1};
K_full = model.K{2};
B_full = alpha * M_full + beta * K_full;

% Consistent uniform load vector P_g (for qy = 1e6 N/m)
P_full = zeros(length(model.DOF), 1);
Le = L / nElt;
for ie = 1:nElt
  idx_e = dof_idx(model.DOF, [ie+0.02; ie+0.06; (ie+1)+0.02; (ie+1)+0.06]);
  P_full(idx_e) = P_full(idx_e) + [qy*Le/2; qy*Le^2/12; qy*Le/2; -qy*Le^2/12];
end

% Reduce g-set -> a-set
T   = Case.T;
K_a = T' * K_full * T;
M_a = T' * M_full * T;
B_a = T' * B_full * T;
P_a = T' * P_full;

%% 2. Solve Eigenmodes (SOL 103), Direct FRF (SOL 108), and Modal FRF (SOL 111)
def_eig = fe_eig(model, [2, 10, 0]);
freqs   = unique([20:1:41, 41.5:0.01:43.5, 44:1:60])';

U_g_direct = sol_direct_frf(K_a, M_a, B_a, P_a, T, freqs);
U_g_modal  = sol_modal_frf(K_a, M_a, B_a, P_a, def_eig.def, T, freqs);

%% 3. Midpoint Displacement & Bending Stress PSD
midNode   = round(nNode / 2);
idx_v_mid = dof_idx(model.DOF, midNode + 0.02);

ie_mid   = nElt / 2;
idx_e12  = dof_idx(model.DOF, [ie_mid + (1:6)'/100; (ie_mid+1) + (1:6)'/100]);
model_e  = struct('Node', model.Node, 'Elt', model.Elt([1, 1 + ie_mid], :), 'pl', model.pl, 'il', model.il);
model_e  = fe_mknl(model_e, '-NoT');
Ke_mid   = model_e.K{2};

H_v_mm   = U_g_direct(idx_v_mid, :) * 1e3;                   % [mm] per 1e6 N/m load
F_int_e  = Ke_mid * U_g_direct(idx_e12, :);                  % [12 x nFreq] element forces
H_sb_MPa = (F_int_e(12, :) * (h / 2) / Iz) * 1e-6;           % [MPa] per 1e6 N/m load

% Unit normalized PSD multiplier = 1.0 (since P_full already uses qy = 1e6 N/m and S_FF = qy^2)
PSD_v_mm2   = sol_random_psd(H_v_mm, 1.0);
PSD_sb_MPa2 = sol_random_psd(H_sb_MPa, 1.0);

[peak_v, i_pk] = max(PSD_v_mm2);
fprintf('Peak Freq: %.4f Hz | Peak Disp PSD: %.2f mm^2/Hz | Peak Stress PSD: %.1f MPa^2/Hz\n', ...
        freqs(i_pk), peak_v, PSD_sb_MPa2(i_pk));
fprintf('Direct vs Modal FRF max rel diff: %.3e\n', ...
        norm(U_g_direct - U_g_modal, 'fro') / norm(U_g_direct, 'fro'));

% Run after run_nafems_5r_modular.m so model, K_a, M_a, B_a, P_a, T, def_eig exist
dt    = 2e-4;                     % 0.2 ms time step (~117 steps per Mode 1 period)
t_vec = 0:dt:0.15;                % 0 to 150 ms
P_a_t = repmat(P_a, 1, length(t_vec)); % Step load applied at t = 0

sol_109 = sol_direct_tran(K_a, M_a, B_a, P_a_t, T, t_vec);
sol_112 = sol_modal_tran(K_a, M_a, B_a, P_a_t, def_eig.def, T, t_vec);

% Shared data recovery for midpoint node (Node 11) and midpoint element (Elt 10)
sys = struct('K_full', K_full, 'M_full', M_full, 'B_full', B_full, ...
             'P_full', repmat(P_full, 1, length(t_vec)));
req = struct('disp', true, 'vel', true, 'acc', true, 'spcforce', true, ...
             'elforce', true, 'stress', true, 'strain', true, ...
             'nodes', [1, 11], 'elements', [10]);

res_109 = recover_results(model, sys, sol_109, req);
res_112 = recover_results(model, sys, sol_112, req);

idx_v11 = dof_idx(res_109.grid_dofs, 11.02);
u_stat  = (T * (K_a \ P_a))(dof_idx(model.DOF, 11.02)) * 1e3;

fprintf('Static midpoint deflection: %.4f mm\n', u_stat);
fprintf('SOL 109 Peak deflection:    %.4f mm | Final (150ms): %.4f mm\n', ...
        max(res_109.disp(idx_v11, :))*1e3, res_109.disp(idx_v11, end)*1e3);
fprintf('SOL 112 Peak deflection:    %.4f mm | Final (150ms): %.4f mm\n', ...
        max(res_112.disp(idx_v11, :))*1e3, res_112.disp(idx_v11, end)*1e3);
fprintf('Max peak bending stress:    %.2f MPa\n', max(abs(res_109.stress{1}))*1e-6);
