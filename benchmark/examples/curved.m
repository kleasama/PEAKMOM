% PEAKMOM gateway: the curved commands on flat 6-node triangles equal the planar ones.
% Run: curved, in MATLAB or Octave with peakmom.mex* on the path.  Prints curved gateway: 1.
function curved
  % 1. Two flat triangles, also as 6-node triangles (mid nodes on the edges).
  K = 3;
  ALL = 15;                                                            % ops: L, nL, K, nK
  RWG = 1;
  v = [0 1 0; 0 0 1; 0 0 0];
  w = v + [3; 0.4; 0.7];
  six = @(v) [v, (v(:, 2) + v(:, 3))/2, (v(:, 3) + v(:, 1))/2, (v(:, 1) + v(:, 2))/2];
  % 2. Pair blocks L, nL, K, nK: cpair against pair.
  a = peakmom('pair', v, w, K, ALL, 32);                               % order 32, forced
  b = peakmom('cpair', six(v), six(w), K, ALL, 14);
  e = 0;
  for f = {'L', 'nL', 'K', 'nK'}
    e = max(e, max(abs(a.(f{1})(:) - b.(f{1})(:)))/max(abs(a.(f{1})(:))));
  end
  % 3. Potentials at a point: A of cpoints against the RWG sum of the planar point moments.
  x = [0.2; 0.3; 0.6];
  c = peakmom('cpoints', six(v), K, x);
  s = peakmom('points', v, K, x);
  A = zeros(3, 3);
  for n = 1:3
    l = norm(v(:, mod(n, 3) + 1) - v(:, mod(n + 1, 3) + 1));
    A(:, n) = l*(v - v(:, n))*s.S;                                     % 2 x area = 1
  end
  % 4. Plane-wave moments of n x f (cpw, rotated): (3, nbf, nd), in the plane of the triangle.
  dirs = [0 0.6; 0 0; 1 -0.8];
  order = 0; p = 1; nbf = 3; tab = []; rot = 1;
  d = peakmom('cpw', six(v), K, dirs, order, RWG, p, nbf, tab, rot);
  ok = e < 1e-9 && max(abs(A(:) - c.A(:)))/max(abs(A(:))) < 1e-6 && isequal(size(d.P), [3 3 2]) ...
       && max(abs(d.P(3, :))) < 1e-14;                                 % n x f is in the plane z = 0
  fprintf('curved gateway: %d\n', ok);
end
