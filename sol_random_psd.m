function [S_out, rank_used] = sol_random_psd(H_resp, S_in, svd_tol)
% SOL_RANDOM_PSD  Fast auto-PSD solver using SVD pseudo-excitation decomposition
%   Inputs:
%     H_resp  : [nOut x nFreq] (single input) or [nOut x nIn x nFreq] FRF matrix
%     S_in    : Scalar / [1 x nFreq] PSD, or [nIn x nIn] / [nIn x nIn x nFreq] Hermitian PSD
%     svd_tol : Optional relative singular value cutoff (default = 1e-7; 0 = exact full rank)
%   Outputs:
%     S_out     : [nOut x nFreq] real output auto-PSD
%     rank_used : [1 x nFreq] number of retained SVD components at each frequency

  if nargin < 3 || isempty(svd_tol)
    svd_tol = 1e-7;
  end

  if ndims(H_resp) == 2
    [nOut, nFreq] = size(H_resp);
    S_in_vec = isscalar(S_in) * repmat(S_in, 1, nFreq) + (~isscalar(S_in)) * reshape(S_in, 1, []);
    S_out = (abs(H_resp).^2) .* repmat(S_in_vec, nOut, 1);
    rank_used = ones(1, nFreq);
    return;
  end

  [nOut, ~, nFreq] = size(H_resp);
  S_out     = zeros(nOut, nFreq);
  rank_used = zeros(1, nFreq);

  % If S_in is frequency-independent [nIn x nIn], factor it ONCE outside the loop
  const_S = (ndims(S_in) == 2);
  if const_S
    L_r = factor_psd_svd(S_in, svd_tol);
    r   = size(L_r, 2);
  end

  for kf = 1:nFreq
    if ~const_S
      L_r = factor_psd_svd(S_in(:, :, kf), svd_tol);
      r   = size(L_r, 2);
    end
    rank_used(kf) = r;

    % Compute [nOut x r] pseudo-responses and sum squared magnitudes across columns
    Y_pseudo = H_resp(:, :, kf) * L_r;
    S_out(:, kf) = sum(abs(Y_pseudo).^2, 2);
  end
end

function L_r = factor_psd_svd(S, tol)
% FACTOR_PSD_SVD  Hermitian PSD decomposition S = L_r * L_r' with rank truncation
  S = 0.5 * (S + S');  % Enforce exact Hermitian symmetry
  [U, Sigma, ~] = svd(S);
  s = diag(Sigma);
  if isempty(s) || s(1) <= 0
    L_r = zeros(size(S, 1), 1);
    return;
  end
  r = sum(s > tol * s(1));
  r = max(r, 1);
  L_r = U(:, 1:r) * diag(sqrt(s(1:r)));
end

