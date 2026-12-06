function idx = dof_idx(DOF_vec, target_dofs)
% DOF_IDX  Find exact row indices for OpenFEM node.dof identifiers (e.g., 4.02)
  dof_int    = round(DOF_vec(:) * 100);
  target_int = round(target_dofs(:) * 100);
  idx = zeros(length(target_int), 1);
  for k = 1:length(target_int)
    hit = find(dof_int == target_int(k), 1);
    if isempty(hit)
      error('dof_idx: DOF %.2f not found in DOF vector.', target_dofs(k));
    end
    idx(k) = hit;
  end
end
