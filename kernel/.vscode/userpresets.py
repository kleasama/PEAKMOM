"""Write kernel/CMakeUserPresets.json: presets intel-release, intel-debug with the oneAPI
environment of oneapi.bat (Windows, once per oneAPI update).  Local file, not in git."""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'CMakeUserPresets.json')


def env_after(bat):
    """Environment after `call bat`, as a dict; exit with its diagnosis if it fails."""
    r = subprocess.run(f'cmd /d /c call "{bat}" && set', capture_output=True, text=True)
    if r.returncode:
        sys.exit(r.stderr.strip() or 'oneapi.bat failed')
    return dict(line.split('=', 1) for line in r.stdout.splitlines() if '=' in line)


def presets(new, old):
    """User presets: variables oneapi.bat set or changed; compilers ifx, icx."""
    old = {k.upper(): v for k, v in old.items()}
    env = {k: v for k, v in sorted(new.items()) if old.get(k.upper()) != v and k[0] != '='}
    comp = {'CMAKE_Fortran_COMPILER': 'ifx', 'CMAKE_C_COMPILER': 'icx', 'CMAKE_CXX_COMPILER': 'icx'}
    return {'version': 3, 'configurePresets': [
        {'name': 'intel-' + b, 'inherits': b, 'environment': env, 'cacheVariables': comp}
        for b in ('release', 'debug')],
        'buildPresets': [{'name': 'intel-' + b, 'configurePreset': 'intel-' + b}
                         for b in ('release', 'debug')],
        'testPresets': [{'name': 'intel-' + b, 'inherits': b, 'configurePreset': 'intel-' + b}
                        for b in ('release', 'debug')]}


if __name__ == '__main__':
    p = presets(env_after(os.path.join(HERE, 'oneapi.bat')), dict(os.environ))
    if 'ONEAPI_ROOT' not in {**os.environ, **p['configurePresets'][0]['environment']}:
        sys.exit('userpresets.py: oneapi.bat set no oneAPI environment')
    with open(OUT, 'w') as f:
        json.dump(p, f, indent=2)
    print('wrote', os.path.normpath(OUT))
