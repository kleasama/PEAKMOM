% Builds the gateway peakmom.mex* beside the library it loads, from MATLAB R2018a or later or
% Octave 8.4 or later (interleaved complex API).  Library folder: lib argument, else ../lib
% (repository), else ../../bin or ../../lib (release package, share/peakmom).  Then addpath of
% that folder makes peakmom(cmd, ...) available.
function lib = build_mex(lib)
  here = fileparts(mfilename('fullpath'));
  if nargin < 1
    lib = '';
    for d = {fullfile(here, '..', 'lib'), fullfile(here, '..', '..', 'bin'), ...
             fullfile(here, '..', '..', 'lib')}
      if ~isempty(dir(fullfile(d{1}, 'peakmom.*'))) && isempty(lib)
        lib = d{1};
      end
    end
    if isempty(lib)
      error('build_mex: no peakmom library in ../lib, ../../bin or ../../lib; pass its folder');
    end
  end
  if exist('OCTAVE_VERSION', 'builtin')
    if compare_versions(OCTAVE_VERSION, '8.4.0', '<')
      error('build_mex: Octave %s found, 8.4 or later required', OCTAVE_VERSION);
    end
    mex('-R2018a', '-o', fullfile(lib, 'peakmom.mex'), fullfile(here, 'peakmom_mex.c'));
  else
    mex('-R2018a', '-outdir', lib, '-output', 'peakmom', fullfile(here, 'peakmom_mex.c'));
  end
end
