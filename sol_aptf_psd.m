function [S_out, rank_used] = sol_aptf_psd(Psi_out, Phi_g, F_patch, patch_cg, w_n, zeta_n, freqs_hz, P_ref, W_diag, c0, resp_type, svd_tol)
% SOL_APTF_PSD  Spatially correlated diffuse acoustic field PSD (Smith et al. APTF method)
%   Inputs:
%     Psi_out   : [nOut x nModes] modal output vectors (mode shapes or modal forces/strains)
%     Phi_g     : [nG x nModes] mass-normalized mode shapes on full g-set
%     F_patch   : [nG x nPatch] static nodal force vectors for unit pressure on each patch
%     patch_cg  : [nPatch x 3] (x, y, z) coordinates of patch centroids
%     w_n       : [nModes x 1] undamped natural frequencies [rad/s]
%     zeta_n    : [nModes x 1] modal critical damping ratios [-]
%     freqs_hz  : [nFreq x 1] evaluation frequencies [Hz]
%     P_ref     : [1 x nFreq] reference pressure auto-PSD [Pa^2/Hz]
%     W_diag    : [nPatch x 1] or [nPatch x nFreq] zone scaling factors W_bb (1.0 if uniform)
%     c0        : Speed of sound in fluid [m/s] (e.g., 343 m/s)
%     resp_type : 'disp', 'vel', 'acc', or 'force' (applies 1, i*w, -w^2, or 1 numerator)
%     svd_tol   : Relative singular value threshold for spatial coherence SVD (default 1e-6)

  if nargin < 12 || isempty(svd_tol), svd_tol = 1e-6; end
  nPatch = size(F_patch, 2);
  nOut   = size(Psi_out, 1);
  nFreq  = length(freqs_hz);

  % 1. Precompute modal patch participation matrix [nModes x nPatch] ONCE
  Gamma_patch = Phi_g' * F_patch;

  % 2. Precompute pairwise patch centroid distance matrix R_bc [nPatch x nPatch]
  dx = patch_cg(:, 1) - patch_cg(:, 1)';
  dy = patch_cg(:, 2) - patch_cg(:, 2)';
  dz = patch_cg(:, 3) - patch_cg(:, 3)';
  R_bc = sqrt(dx.^2 + dy.^2 + dz.^2);

  S_out     = zeros(nOut, nFreq);
  rank_used = zeros(1, nFreq);

  for kf = 1:nFreq
    w = 2 * pi * freqs_hz(kf);
    kappa = w / c0;

    % Diffuse-field spatial coherence Gamma_bc = sin(kappa * R_bc) / (kappa * R_bc)
    x_kr = kappa * R_bc;
    Gamma_coh = ones(nPatch, nPatch);
    nz = (x_kr > 1e-10);
    Gamma_coh(nz) = sin(x_kr(nz)) ./ x_kr(nz);

    % Apply zone scaling W_bb(w) and reference spectrum P_ref(w)
    w_vec = W_diag(:, min(kf, size(W_diag, 2)));
    sqrt_w = sqrt(w_vec(:) * P_ref(kf));
    S_pp = (sqrt_w * sqrt_w') .* Gamma_coh;

    % SVD truncation of spatial pressure PSD -> L_r [nPatch x r]
    [U, Sigma, ~] = svd(S_pp);
    s = diag(Sigma);
    r = max(1, sum(s > svd_tol * s(1)));
    rank_used(kf) = r;
    L_r = U(:, 1:r) * diag(sqrt(s(1:r)));

    % Modal transfer function diagonal D(w) [nModes x 1]
    switch lower(resp_type)
      case 'acc',   num = -w^2;
      case 'vel',   num = 1i * w;
      otherwise,    num = 1.0;   % 'disp' or 'force' / 'strain'
    end
    H_modal = num ./ ((w_n.^2 - w^2) + 1i * (2 * zeta_n .* w_n * w));

    % Multiply in optimal order: [nOut x nModes] * ([nModes x 1] .* ([nModes x nPatch] * [nPatch x r]))
    Q_pseudo = repmat(H_modal, 1, r) .* (Gamma_patch * L_r);
    Y_pseudo = Psi_out * Q_pseudo;
    S_out(:, kf) = sum(abs(Y_pseudo).^2, 2);
  end
end

