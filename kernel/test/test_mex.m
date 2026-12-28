% MATLAB/Octave gateway: arrays of the wrong size give an error, not a wrong block.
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
    ok = refused(bad{i, 1}, bad{i, 2}) && ok;
  end
  fprintf('gateway input: %d\n', ok);
end

% True if the call c gives the error of argument at.
function r = refused(at, c)
  r = false;
  try
    peakmom(c{:});
    fprintf('accepted: %s, argument %d\n', c{1}, at);
  catch e
    r = strcmp(e.identifier, 'peakmom:argument') && ~isempty(strfind(e.message, sprintf('argument %d:', at)));
    if ~r
      fprintf('%s, argument %d: %s\n', c{1}, at, e.message);
    end
  end
end
