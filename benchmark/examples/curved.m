% Curved commands of the gateway on flat 6-node triangles: cpair equals pair; cpoints and cpw
% return (3, nbf, n) arrays; A of cpoints equals the RWG sum of the planar point moments.
function curved
  K = 3;
  v = [0 1 0; 0 0 1; 0 0 0];
  w = v + [3; 0.4; 0.7];
  six = @(v) [v, (v(:, 2) + v(:, 3))/2, (v(:, 3) + v(:, 1))/2, (v(:, 1) + v(:, 2))/2];
  a = peakmom('pair', v, w, K, 15, 32);
  b = peakmom('cpair', six(v), six(w), K, 15, 14);
  e = 0;
  for f = {'L', 'nL', 'K', 'nK'}
    e = max(e, max(abs(a.(f{1})(:) - b.(f{1})(:)))/max(abs(a.(f{1})(:))));
  end
  x = [0.2; 0.3; 0.6];
  c = peakmom('cpoints', six(v), K, x);
  s = peakmom('points', v, K, x);
  A = zeros(3, 3);
  for n = 1:3
    l = norm(v(:, mod(n, 3) + 1) - v(:, mod(n + 1, 3) + 1));
    A(:, n) = l*(v - v(:, n))*s.S;                                     % 2 x area = 1
  end
  d = peakmom('cpw', six(v), K, [0 0.6; 0 0; 1 -0.8], 0, 1, 1, 3, [], 1);
  ok = e < 1e-9 && max(abs(A(:) - c.A(:)))/max(abs(A(:))) < 1e-6 && isequal(size(d.P), [3 3 2]) ...
       && max(abs(d.P(3, :))) < 1e-14;                                 % n x f is in the plane z = 0
  fprintf('curved gateway: %d\n', ok);
end
