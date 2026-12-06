function [sol, Q_modal] = sol_modal_tran(K_a, M_a, B_a, P_a_t, Phi_a, T, t_vec, u0_a, v0_a)
% SOL_MODAL_TRAN  Modal time-domain transient integration (MYSTRAN SOL 112)
%   Uses exact piecewise-linear Duhamel recursion when B_hh is diagonal,
%   and Newmark-beta on [nModes x nModes] when non-proportional damping couples modes.
%
%   Outputs:
%     sol     : Struct with fields domain, x, U_g, V_g, A_g
%     Q_modal : Modal displacement coordinates [nModes x nSteps]

  nA     = size(K_a, 1);
  nModes = size(Phi_a, 2);
  nSteps = length(t_vec);
  dt     = t_vec(2) - t_vec(1);

  if nargin < 8 || isempty(u0_a), u0_a = zeros(nA, 1); end
  if nargin < 9 || isempty(v0_a), v0_a = zeros(nA, 1); end

  % 1. Mass-normalize eigenvectors: Phi_a' * M_a * Phi_a = I
  for im = 1:nModes
    m_ii = Phi_a(:, im)' * M_a * Phi_a(:, im);
    Phi_a(:, im) = Phi_a(:, im) / sqrt(m_ii);
  end

  % 2. Project onto modal basis (h-set)
  K_hh  = full(Phi_a' * K_a * Phi_a);
  M_hh  = full(Phi_a' * M_a * Phi_a);
  B_hh  = full(Phi_a' * B_a * Phi_a);
  P_h_t = full(Phi_a' * P_a_t);

  % Initial modal coordinates (projected via M_a orthogonality: q0 = Phi_a' * M_a * u0_a)
  q0  = full(Phi_a' * (M_a * u0_a));
  dq0 = full(Phi_a' * (M_a * v0_a));

  off_diag = norm(B_hh - diag(diag(B_hh)), 'fro');
  if off_diag <= 1e-12 * max(1, norm(B_hh, 'fro'))
    % Exact piecewise-linear recursive integration (standard NASTRAN SOL 112)
    Q_modal  = zeros(nModes, nSteps);
    dQ_modal = zeros(nModes, nSteps);
    ddQ_modal = zeros(nModes, nSteps);

    w_n    = sqrt(max(diag(K_hh), 0));
    zeta_n = diag(B_hh) ./ max(2 * w_n, eps);

    Q_modal(:, 1)   = q0;
    dQ_modal(:, 1)  = dq0;
    ddQ_modal(:, 1) = P_h_t(:, 1) - diag(B_hh) .* dq0 - diag(K_hh) .* q0;

    for im = 1:nModes
      wn   = w_n(im);
      zeta = zeta_n(im);
      f_t  = P_h_t(im, :);

      if wn < 1e-10
        % Rigid-body mode (wn = 0): exact double integration of piecewise-linear force
        q  = q0(im);
        dq = dq0(im);
        for kt = 1:(nSteps - 1)
          f0 = f_t(kt);
          f1 = f_t(kt + 1);
          q_next  = q + dq * dt + (dt^2 / 6.0) * (2.0 * f0 + f1);
          dq_next = dq + (dt / 2.0) * (f0 + f1);
          Q_modal(im, kt + 1)   = q_next;
          dQ_modal(im, kt + 1)  = dq_next;
          ddQ_modal(im, kt + 1) = f1;
          q = q_next; dq = dq_next;
        end
      elseif zeta < 1.0
        % Underdamped mode (0 <= zeta < 1): exact Duhamel coefficients (A, B, C, D, A', B', C', D')
        wd   = wn * sqrt(1.0 - zeta^2);
        zw   = zeta * wn;
        e_zw = exp(-zw * dt);
        sn   = sin(wd * dt);
        cs   = cos(wd * dt);

        A  = e_zw * ((zw / wd) * sn + cs);
        B  = e_zw * (sn / wd);
        Ap = -e_zw * ((wn^2 / wd) * sn);
        Bp = e_zw * (cs - (zw / wd) * sn);

        wn2 = wn^2;
        wn3 = wn^3;
        C  = (1.0 / (wn2 * dt)) * (2.0 * zeta / wn + e_zw * (((1.0 - 2.0 * zeta^2) / wd - (2.0 * zeta / wn)) * sn - (1.0 + 2.0 * zeta * wn * dt / wn2 * 0) * cs));
        % Exact standard recurrence coefficients for linear ramp f(tau) = f0 + ((f1 - f0)/dt)*tau:
        C  = (1.0 / wn2) * (1.0 - A) - (1.0 / (wn2 * dt)) * (dt - (2.0 * zeta / wn) * (1.0 - A) - B);
        D  = (1.0 / (wn2 * dt)) * (dt - (2.0 * zeta / wn) * (1.0 - A) - B);
        Cp = -(1.0 / wn2) * Ap - (1.0 / (wn2 * dt)) * (1.0 - (2.0 * zeta / wn) * (-Ap) - Bp);
        Dp = (1.0 / (wn2 * dt)) * (1.0 - (2.0 * zeta / wn) * (-Ap) - Bp);

        q  = q0(im);
        dq = dq0(im);
        for kt = 1:(nSteps - 1)
          f0 = f_t(kt);
          f1 = f_t(kt + 1);
          q_next  = A  * q + B  * dq + C  * f0 + D  * f1;
          dq_next = Ap * q + Bp * dq + Cp * f0 + Dp * f1;
          Q_modal(im, kt + 1)   = q_next;
          dQ_modal(im, kt + 1)  = dq_next;
          ddQ_modal(im, kt + 1) = f1 - 2.0 * zw * dq_next - wn2 * q_next;
          q = q_next; dq = dq_next;
        end
      else
        % Overdamped / critically damped fallback via modal Newmark-beta
        sol_m = sol_direct_tran(K_hh(im,im), M_hh(im,im), B_hh(im,im), f_t, 1, t_vec, q0(im), dq0(im));
        Q_modal(im, :)   = sol_m.U_g;
        dQ_modal(im, :)  = sol_m.V_g;
        ddQ_modal(im, :) = sol_m.A_g;
      end
    end

    sol.domain = 'time';
    sol.x      = t_vec(:)';
    sol.U_g    = T * (Phi_a * Q_modal);
    sol.V_g    = T * (Phi_a * dQ_modal);
    sol.A_g    = T * (Phi_a * ddQ_modal);
  else
    % Coupled non-proportional damping: integrate [nModes x nModes] via Newmark-beta
    sol_m   = sol_direct_tran(K_hh, M_hh, B_hh, P_h_t, eye(nModes), t_vec, q0, dq0);
    Q_modal = sol_m.U_g;
    sol.domain = 'time';
    sol.x      = t_vec(:)';
    sol.U_g    = T * (Phi_a * sol_m.U_g);
    sol.V_g    = T * (Phi_a * sol_m.V_g);
    sol.A_g    = T * (Phi_a * sol_m.A_g);
  end
end

