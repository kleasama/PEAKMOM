% Builds the gateway peakmom.mex* into ../lib, beside the libraries it loads, from MATLAB R2018a
% or later or Octave 8.4 or later (interleaved complex API, no separate-complex path); then
% addpath of that folder makes peakmom(cmd, ...) available.
function build_mex
  here = fileparts(mfilename('fullpath'));
  lib = fullfile(here, '..', 'lib');
  if ~exist(lib, 'dir')
    error('build_mex: %s not found; build the libraries first', lib);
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
