function sol = sol_direct_tran(K_a, M_a, B_a, P_a_t, T, t_vec, u0_a, v0_a)
% SOL_DIRECT_TRAN  Direct time-domain transient integration (MYSTRAN SOL 109)
%   Uses Newmark-beta average acceleration (gamma = 0.5, beta = 0.25) with
%   a single factorization of K_eff before the time-stepping loop.
%
%   Inputs:
%     K_a, M_a, B_a : Active (a-set) stiffness, mass, and viscous damping [nA x nA]
%     P_a_t         : Active force time history [nA x nSteps]
%     T             : Constraint transformation matrix [nG x nA] (u_g = T * u_a)
%     t_vec         : Uniformly spaced time vector [1 x nSteps] or [nSteps x 1] [s]
%     u0_a, v0_a    : Optional initial active displacement and velocity [nA x 1]
%   Output:
%     sol           : Struct with fields domain, x, U_g, V_g, A_g, P_g

  nA     = size(K_a, 1);
  nSteps = length(t_vec);
  dt     = t_vec(2) - t_vec(1);

  if nargin < 7 || isempty(u0_a), u0_a = zeros(nA, 1); end
  if nargin < 8 || isempty(v0_a), v0_a = zeros(nA, 1); end

  % Newmark-beta average acceleration constants (unconditionally stable, zero numerical damping)
  gamma = 0.5;
  beta  = 0.25;
  a0 = 1.0 / (beta * dt^2);
  a1 = gamma / (beta * dt);
  a2 = 1.0 / (beta * dt);
  a3 = 1.0 / (2.0 * beta) - 1.0;
  a4 = gamma / beta - 1.0;
  a5 = (dt / 2.0) * (gamma / beta - 2.0);
  a6 = dt * (1.0 - gamma);
  a7 = gamma * dt;

  use_dense = (nA <= 1500);
  if use_dense
    K_d = full(K_a);
    M_d = full(M_a);
    B_d = full(B_a);
  else
    K_d = K_a; M_d = M_a; B_d = B_a;
  end

  % Compute consistent initial acceleration: M_a * a0_a = P(0) - B_a * v0_a - K_a * u0_a
  rhs0 = P_a_t(:, 1) - B_d * v0_a - K_d * u0_a;
  a0_a = M_d \ rhs0;

  % Form and factor effective stiffness K_eff ONCE before time loop
  K_eff = K_d + a1 * B_d + a0 * M_d;
  if use_dense
    [R_chol, flag] = chol(0.5 * (K_eff + K_eff'));
    use_chol = (flag == 0);
    if ~use_chol
      [L_lu, U_lu, P_lu] = lu(K_eff);
    end
  else
    [L_lu, U_lu, P_lu, Q_lu] = lu(K_eff);
  end

  U_a = zeros(nA, nSteps);
  V_a = zeros(nA, nSteps);
  A_a = zeros(nA, nSteps);

  U_a(:, 1) = u0_a;
  V_a(:, 1) = v0_a;
  A_a(:, 1) = a0_a;

  u_prev = u0_a;
  v_prev = v0_a;
  a_prev = a0_a;

  for kt = 2:nSteps
    rhs = P_a_t(:, kt) ...
        + M_d * (a0 * u_prev + a2 * v_prev + a3 * a_prev) ...
        + B_d * (a1 * u_prev + a4 * v_prev + a5 * a_prev);

    if use_dense
      if use_chol
        u_curr = R_chol \ (R_chol' \ rhs);
      else
        u_curr = U_lu \ (L_lu \ (P_lu * rhs));
      end
    else
      u_curr = Q_lu * (U_lu \ (L_lu \ (P_lu * rhs)));
    end

    a_curr = a0 * (u_curr - u_prev) - a2 * v_prev - a3 * a_prev;
    v_curr = v_prev + a6 * a_prev + a7 * a_curr;

    U_a(:, kt) = u_curr;
    V_a(:, kt) = v_curr;
    A_a(:, kt) = a_curr;

    u_prev = u_curr;
    v_prev = v_curr;
    a_prev = a_curr;
  end

  sol.domain = 'time';
  sol.x      = t_vec(:)';
  sol.U_g    = T * U_a;
  sol.V_g    = T * V_a;
  sol.A_g    = T * A_a;
end

