% PEAKMOM tutorial: bistatic RCS of a PEC plate of 1 x 1 wavelengths, RWG Galerkin EFIE
% (e^{-iwt}).  MATLAB and Octave, with the gateway peakmom.mex* on the path.
function plate
  ETA = 376.730313668; K = 2*pi; N = 8;

  % 1. Mesh (the caller's): PEAKMOM only ever sees triangles as 3 x 3 vertex coordinates.
  [c, r] = meshgrid(0:N-1, 0:N-1);
  i = reshape(r'*(N + 1) + c', [], 1);
  tri = [i, i + 1, i + N + 2; i, i + N + 2, i + N + 1]';               % (3, nt), 0-based nodes
  nt = size(tri, 2);
  verts = zeros(3, 3, nt);                                             % (xyz, vertex, triangle)
  verts(1, :, :) = mod(tri, N + 1)/N;
  verts(2, :, :) = floor(tri/(N + 1))/N;

  % 2. RWG unknowns: row n of T holds +1 and -1 at the two half functions a + 3 (t - 1) (free
  %    vertex a of triangle t) that share interior edge n.
  e1 = tri([2 3 1], :);
  e2 = tri([3 1 2], :);
  [~, ~, id] = unique(sort([e1(:), e2(:)], 2), 'rows');                % edge of each half function
  [id, half] = sort(id);
  n = find(id(1:end-1) == id(2:end));                                  % edges with two triangles
  T = sparse([1:numel(n), 1:numel(n)], [half(n); half(n + 1)], [ones(size(n)); -ones(size(n))], ...
             numel(n), 3*nt);

  % 3. Each pair of triangles: L(a, b, t, s) = <f_a, L f_b>.
  L = zeros(3, 3, nt, nt);
  for s = 1:nt
    for t = 1:nt
      r = peakmom('pair', verts(:, :, t), verts(:, :, s), K, 1);
      L(:, :, t, s) = r.L;
    end
  end

  % 4. eta Z I = V over the unknowns.
  Z = ETA*T*reshape(permute(L, [1 3 2 4]), 3*nt, 3*nt)*T.';
  current = Z\tested_wave(verts, T, K, [1; 0; 0], [0; 0; -1]);

  % 6. sigma/lambda^2 of the theta component in the plane phi = 0: far field at d = -r.
  theta = (-90:90)*pi/180;
  rhat = [sin(theta); 0*theta; cos(theta)];
  that = [cos(theta); 0*theta; -sin(theta)];
  far = 1i*K*ETA/(4*pi)*(current.'*tested_wave(verts, T, K, that, -rhat));
  sigma = 10*log10(4*pi*abs(far).^2);
  fprintf('sigma(%2d deg) = %8.4f dB\n', [0 30 60; sigma(91 + [0 30 60])]);
end

% 5. <f, u exp(ik d.r)> over the unknowns for the unit vectors u(:, i) and directions d(:, i).
function w = tested_wave(verts, T, K, u, d)
  half = zeros(size(T, 2), size(d, 2));
  for t = 1:size(verts, 3)
    v = verts(:, :, t);
    P = zeros(3, size(d, 2));
    for i = 1:size(d, 2)
      m = peakmom('pw', v, K, d(:, i), 1);
      P(:, i) = m.P;
    end
    a2 = norm(cross(v(:, 2) - v(:, 1), v(:, 3) - v(:, 1)));
    for a = 1:3
      l = norm(v(:, mod(a, 3) + 1) - v(:, mod(a + 1, 3) + 1));
      fk = l/a2*(v - v(:, a));                                         % f_a(p_j), RWG half function
      half(a + 3*(t - 1), :) = sum((fk.'*u).*P, 1);
    end
  end
  w = T*half;
end
