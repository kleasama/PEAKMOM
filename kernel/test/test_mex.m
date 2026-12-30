% MATLAB/Octave gateway: arrays of the wrong size give an error, not a wrong block; status text;
% n x f of curved tables without dh; help text.
% Run: test_mex, with peakmom.mex* on the path.  Prints gateway input: 1.
function test_mex
  v = [0 1 0; 0 0 1; 0 0 0];
  six = [v, [0.5 0 0.5; 0.5 0.5 0; 0 0 0]];
  x = [0.2; 0.3; 0.6];
  ok = true;
  % Accepted: command and outputs of one good call each.
  ok = ok && isequal(size(peakmom('pair', v, v + 3, 1, 1).L), [3 3]);
  ok = ok && isequal(size(peakmom('cpair', six, six + 3, 1, 1).L), [3 3]);
  ok = ok && isequal(size(peakmom('points', v, 1, [x, 2*x]).S), [3 2]);
  ok = ok && isequal(size(peakmom('cpoints', six, 1, [x, 2*x]).Phi), [3 2]);
  % Refused, each by the argument that is wrong.
  bad = {2, {'pair', six, v, 1}; 3, {'pair', v, v(1:2, :), 1}; 2, {'pair', v(:), v, 1}; ...
         2, {'cpair', v, six, 1}; 3, {'cpair', six, six', 1}; ...
         2, {'points', six, 1, x}; 4, {'points', v, 1, ones(6, 3)}; 4, {'points', v, 1, x'}; ...
         4, {'points', v, 1, ones(4, 1)}; 4, {'points', v, 1, zeros(3, 0)}; 4, {'points', v, 1}; ...
         2, {'pw', six, 1, [0; 0; 1]}; 4, {'pw', v, 1, [0 0 1]}; ...
         2, {'cpoints', six', 1, x}; 4, {'cpoints', six, 1, ones(6, 3)}; ...
         2, {'cpw', v, 1, [0; 0; 1]}; 4, {'cpw', six, 1, [0 0 1]}; ...
         7, {'pair', v, v, 1, 1, 0, [1 1 1]}; 9, {'pair', v, v, 1, 1, 0, [1 1], 1, [-1 3]}; ...
         9, {'cpair', six, six, 1, 1, 0, [1 1], 1, [3 0]}};
  for i = 1:size(bad, 1)
    ok = refused(bad{i, 2}, 'peakmom:argument', sprintf('argument %d:', bad{i, 1})) && ok;
  end
  % Status of the library: number and text.
  bad = {2, 'invalid argument', {'pair', v, v, 1, 0}; 3, 'nonfinite', {'pair', v, v*Inf, 1}; ...
         4, 'degenerate', {'pair', v, 0*v, 1}};
  for i = 1:size(bad, 1)
    ok = refused(bad{i, 3}, 'peakmom:status', sprintf('status %d, %s', bad{i, 1:2})) && ok;
  end
  % Curved n x f of the RWG tables: {fh} and {fh, dh} give the n x RWG block; f itself needs dh.
  l = [sqrt(2), 1, 1];                                                 % edge opposite vertex a
  u = [0 1 0; 0 0 1];
  fh = zeros(2, 3, 3);
  for a = 1:3
    fh(:, :, a) = l(a)*(u - u(:, a));
  end
  dh = 2*ones(3, 1)*l;
  c = {six, six + 3, 1, 1, 0};
  L = peakmom('cpair', c{:}, [1 2]).L;
  for t = {{fh}, {fh, dh}}
    e = peakmom('cpair', c{:}, [1 3], 1, [3 3], [], t{1}).L - L;
    ok = ok && norm(e) < 1e-14*norm(L);
  end
  ok = refused({'cpair', c{:}, [1 0], 1, [3 3], [], {fh}}, 'peakmom:argument', 'argument 11:') && ok;
  % Help text beside the gateway names each command.
  text = evalc('help peakmom');
  for f = {'version', 'pair', 'points', 'pw', 'cpair', 'cpoints', 'cpw'}
    ok = ok && ~isempty(strfind(text, ['peakmom(''' f{1} '''']));
  end
  fprintf('gateway input: %d\n', ok);
end

% True if the call c gives the error id with this text.
function r = refused(c, id, text)
  r = false;
  try
    peakmom(c{:});
    fprintf('accepted: %s, not %s\n', c{1}, text);
  catch e
    r = strcmp(e.identifier, id) && ~isempty(strfind(e.message, text));
    if ~r
      fprintf('%s, not %s: %s\n', c{1}, text, e.message);
    end
  end
end
