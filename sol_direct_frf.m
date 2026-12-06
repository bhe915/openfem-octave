function U_g = sol_direct_frf(K_a, M_a, B_a, P_a, T, freqs_hz)
% SOL_DIRECT_FRF  Direct complex frequency response (equivalent to MYSTRAN SOL 108)
%   Inputs:
%     K_a, M_a, B_a : Active (a-set) stiffness, mass, and viscous damping matrices [nA x nA]
%     P_a           : Active complex load vector [nA x 1] or [nA x nFreq]
%     T             : Constraint transformation matrix [nG x nA] (u_g = T * u_a)
%     freqs_hz      : Frequency vector [Hz] [nFreq x 1]
%   Output:
%     U_g           : Full g-set complex displacement response [nG x nFreq]

  nG    = size(T, 1);
  nFreq = length(freqs_hz);
  U_g   = zeros(nG, nFreq);

  % Convert sparse to full once if system is small/medium (< 1500 DOFs) for fast LAPACK zgesv
  use_dense = (size(K_a, 1) <= 1500);
  if use_dense
    K_d = full(K_a);
    M_d = full(M_a);
    B_d = full(B_a);
  end

  for kf = 1:nFreq
    w = 2 * pi * freqs_hz(kf);
    if size(P_a, 2) > 1
      rhs = P_a(:, kf);
    else
      rhs = P_a;
    end

    if use_dense
      Z_a = (-w^2) * M_d + (1i * w) * B_d + K_d;
      u_a = Z_a \ rhs;
    else
      Z_a = (-w^2) * M_a + (1i * w) * B_a + K_a;
      u_a = Z_a \ rhs;
    end

    U_g(:, kf) = T * u_a;
  end
end

