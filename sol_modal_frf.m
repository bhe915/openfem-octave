function [U_g, Q_modal] = sol_modal_frf(K_a, M_a, B_a, P_a, Phi_a, T, freqs_hz)
% SOL_MODAL_FRF  Modal complex frequency response (equivalent to MYSTRAN SOL 111)
%   Inputs:
%     K_a, M_a, B_a : Active (a-set) stiffness, mass, and damping matrices [nA x nA]
%     P_a           : Active complex load vector [nA x 1] or [nA x nFreq]
%     Phi_a         : Active eigenvectors [nA x nModes]
%     T             : Constraint transformation matrix [nG x nA] (u_g = T * u_a)
%     freqs_hz      : Frequency vector [Hz] [nFreq x 1]
%   Outputs:
%     U_g           : Full g-set complex displacement response [nG x nFreq]
%     Q_modal       : Modal generalized coordinates [nModes x nFreq]

  nModes = size(Phi_a, 2);
  nFreq  = length(freqs_hz);

  % 1. Ensure exact mass-normalization: Phi_a' * M_a * Phi_a = I
  for im = 1:nModes
    m_ii = Phi_a(:, im)' * M_a * Phi_a(:, im);
    Phi_a(:, im) = Phi_a(:, im) / sqrt(m_ii);
  end

  % 2. Project a-set matrices onto modal basis (h-set: KHH, MHH, BHH, PH)
  K_hh = full(Phi_a' * K_a * Phi_a);
  M_hh = full(Phi_a' * M_a * Phi_a);
  B_hh = full(Phi_a' * B_a * Phi_a);
  P_h  = full(Phi_a' * P_a);

  % 3. Solve modal equations (fast uncoupled scalar path vs. coupled ZHH solve)
  off_diag = norm(B_hh - diag(diag(B_hh)), 'fro');
  if off_diag <= 1e-12 * max(1, norm(B_hh, 'fro'))
    % Uncoupled diagonal BHH (standard NASTRAN/MYSTRAN TABDMP1 / Rayleigh path)
    k_diag = diag(K_hh);           % [nModes x 1]
    m_diag = diag(M_hh);           % [nModes x 1]
    b_diag = diag(B_hh);           % [nModes x 1]
    w_row  = 2 * pi * freqs_hz(:)'; % [1 x nFreq]
    denom  = k_diag - (m_diag * (w_row.^2)) + 1i * (b_diag * w_row);
    if size(P_h, 2) == 1
      Q_modal = repmat(P_h, 1, nFreq) ./ denom;
    else
      Q_modal = P_h ./ denom;
    end
  else
    % Coupled non-proportional damping: solve [nModes x nModes] complex system
    Q_modal = zeros(nModes, nFreq);
    for kf = 1:nFreq
      w = 2 * pi * freqs_hz(kf);
      rhs_h = P_h(:, min(kf, size(P_h, 2)));
      Z_hh = (-w^2) * M_hh + (1i * w) * B_hh + K_hh;
      Q_modal(:, kf) = Z_hh \ rhs_h;
    end
  end

  % 4. Back-transform modal (h-set) -> active (a-set) -> full (g-set)
  U_g = T * (Phi_a * Q_modal);
end

