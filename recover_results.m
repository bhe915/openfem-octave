function res = recover_results(model, sys, sol, req)
% RECOVER_RESULTS  Shared request-driven data recovery (MYSTRAN LINK9 architecture)
%   Works uniformly for both frequency-domain (SOL 108/111) and time-domain (SOL 109/112).
%
%   Inputs:
%     model : OpenFEM model struct (.Node, .Elt, .DOF, .pl, .il)
%     sys   : System matrices struct (.K_full, .M_full, .B_full, .P_full)
%     sol   : Solution struct (.domain = 'freq'|'time', .x, .U_g, optional .V_g, .A_g)
%     req   : Request struct with boolean flags and optional ID filters:
%               .disp     (bool)   .nodes    (vector of NodeIDs, [] = all)
%               .vel      (bool)   .elements (vector of EltIDs,  [] = all)
%               .acc      (bool)
%               .spcforce (bool)
%               .elforce  (bool)
%               .stress   (bool)
%               .strain   (bool)

  res = struct('domain', sol.domain, 'x', sol.x);
  nPts = size(sol.U_g, 2);

  % Ensure V_g and A_g exist (for frequency domain: V = i*w*U, A = -w^2*U)
  if strcmpi(sol.domain, 'freq')
    w_row = 2 * pi * sol.x(:)';
    V_g = sol.U_g .* repmat(1i * w_row, size(sol.U_g, 1), 1);
    A_g = sol.U_g .* repmat(-(w_row.^2), size(sol.U_g, 1), 1);
  else
    V_g = sol.V_g;
    A_g = sol.A_g;
  end

  % Determine requested g-set DOF rows for grid outputs
  if ~isfield(req, 'nodes') || isempty(req.nodes)
    grid_rows = (1:length(model.DOF))';
  else
    node_ids_all = floor(model.DOF);
    grid_rows = find(ismember(node_ids_all, req.nodes(:)));
  end
  res.grid_dofs = model.DOF(grid_rows);

  % 1. Grid Displacements, Velocities, Accelerations
  if isfield(req, 'disp') && req.disp
    res.disp = sol.U_g(grid_rows, :);
  end
  if isfield(req, 'vel') && req.vel
    res.vel = V_g(grid_rows, :);
  end
  if isfield(req, 'acc') && req.acc
    res.acc = A_g(grid_rows, :);
  end

  % 2. SPC Reaction Forces: Q_sg = M_gg*A_g + B_gg*V_g + K_gg*U_g - P_g
  if isfield(req, 'spcforce') && req.spcforce
    if isfield(sys, 'P_full') && ~isempty(sys.P_full)
      P_g = sys.P_full;
      if size(P_g, 2) == 1 && nPts > 1
        P_g = repmat(P_g, 1, nPts);
      end
    else
      P_g = zeros(size(sol.U_g));
    end
    Q_g = sys.M_full * A_g + sys.B_full * V_g + sys.K_full * sol.U_g - P_g;
    res.spcforce = Q_g(grid_rows, :);
  end

  % 3. Element Forces, Stresses, and Strains (only loop over requested elements)
  want_ef = isfield(req, 'elforce') && req.elforce;
  want_st = isfield(req, 'stress')  && req.stress;
  want_ep = isfield(req, 'strain')  && req.strain;

  if want_ef || want_st || want_ep
    [EGroup, nGroup] = getegroup(model.Elt);
    out_idx = 0;

    for jGroup = 1:nGroup
      ElemF = feutil('getelemf', model.Elt(EGroup(jGroup), :));
      rows  = (EGroup(jGroup) + 1):(EGroup(jGroup + 1) - 1);

      for r = rows
        elt_row = model.Elt(r, :);
        % Extract EltId (column 8 for beam1)
        elt_id = elt_row(8);
        if isfield(req, 'elements') && ~isempty(req.elements) && ~ismember(elt_id, req.elements)
          continue;
        end

        out_idx = out_idx + 1;
        res.elt_ids(out_idx, 1) = elt_id;

        if strcmpi(ElemF, 'beam1')
          n1 = elt_row(1); n2 = elt_row(2);
          pro_id = elt_row(4);
          idx_e12 = dof_idx(model.DOF, [n1 + (1:6)'/100; n2 + (1:6)'/100]);

          % Build single-element stiffness Ke [12x12] in global coordinates
          model_e = struct('Node', model.Node, 'Elt', [model.Elt(EGroup(jGroup), :); elt_row], ...
                           'pl', model.pl, 'il', model.il);
          model_e = fe_mknl(model_e, '-NoT');
          Ke_g = full(model_e.K{2});

          % Element nodal forces in global coordinates: F_e = Ke_g * u_e [12 x nPts]
          F_e = Ke_g * sol.U_g(idx_e12, :);
          if want_ef
            res.elforce{out_idx} = F_e;
          end

          % Bending stress & strain at end 2 (Node n2) for rectangular/general p_beam
          if want_st || want_ep
            il_row = model.il(model.il(:, 1) == pro_id, :);
            Iz = il_row(4);
            A  = il_row(6);
            % Height h from Iz = b*h^3/12 and A = b*h -> h = sqrt(12 * Iz / A)
            h_sec = sqrt(12.0 * Iz / A);
            % Transform global force/moment at Node 2 to local beam axis x_loc
            p1 = model.Node(model.Node(:, 1) == n1, 5:7);
            p2 = model.Node(model.Node(:, 1) == n2, 5:7);
            ex = (p2 - p1) / norm(p2 - p1);
            % beam1 convention: v_ref defines local plane 1 (ex, ey), ez = ex x ey
            v_ref = elt_row(5:7);
            ey = v_ref - dot(v_ref, ex) * ex; ey = ey / norm(ey);
            ez = cross(ex, ey);
            R_lg = [ex; ey; ez]; % 3x3 local-from-global rotation

            F2_loc = R_lg * F_e(7:9, :);
            M2_loc = R_lg * F_e(10:12, :);

            % Axial + peak bending stress at extreme fiber (both bending planes)
            sig_x = (F2_loc(1, :) / A) + (abs(M2_loc(2, :)) + abs(M2_loc(3, :))) * (h_sec / 2.0) / Iz;
            if want_st
              res.stress{out_idx} = sig_x;
            end
            if want_ep
              mat_id = elt_row(3);
              E_mod  = model.pl(model.pl(:, 1) == mat_id, 3);
              res.strain{out_idx} = sig_x / E_mod;
            end
          end
        end
      end
    end
  end
end

