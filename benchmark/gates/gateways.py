"""Every gateway against an installed PEAKMOM (cmake --install tree or unpacked release):
C, C++, Fortran (find_package and pkg-config), Python, Octave (build_mex, plate, curved).
Usage: gateways.py PREFIX [--cache CMakeCache.txt]; compilers from the cache, else FC, CC, CXX.
Runs on a copy in a folder with a space in its name: the package stays as installed.
Exit 1 if a gateway fails; Octave is skipped if octave-cli is absent."""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

RCS = '0 deg) =  10.229'


def run(cmd, env=None, cwd=None):
    """(ok, output) of cmd."""
    r = subprocess.run(cmd, env=env, cwd=cwd, capture_output=True, text=True)
    return r.returncode == 0, r.stdout + r.stderr


def cache_compilers(path):
    """-D options for the C, C++ and Fortran compilers in a CMakeCache.txt."""
    out = []
    for line in open(path):
        for lang in ('C', 'CXX', 'Fortran'):
            key = f'CMAKE_{lang}_COMPILER:'
            if line.startswith(key) and not line.rstrip().endswith('NOTFOUND'):
                out.append(f'-DCMAKE_{lang}_COMPILER={line.split("=", 1)[1].strip()}')
    return out


def compiled(prefix, share, comp):
    """C, C++, Fortran examples: configure, build, ctest."""
    with tempfile.TemporaryDirectory() as b:
        ok, out = run(['cmake', '-S', os.path.join(share, 'examples'), '-B', b, '-G', 'Ninja',
                       f'-DCMAKE_PREFIX_PATH={prefix}', *comp])
        if ok:
            ok, out = run(['cmake', '--build', b])
        if ok:
            ok, out = run(['ctest', '--test-dir', b, '--output-on-failure'])
        return ok and 'cpp' in out, out


def python(prefix, share):
    """plate.py with the package beside the library, no PEAKMOM_DLL."""
    env = {k: v for k, v in os.environ.items() if k != 'PEAKMOM_DLL'}
    pkg = [d for d in ('bin', 'lib') if os.path.isdir(os.path.join(prefix, d, 'peakmom'))]
    if not pkg:
        return False, 'no peakmom package in bin or lib'
    env['PYTHONPATH'] = os.path.join(prefix, pkg[0])
    ok, out = run([sys.executable, os.path.join(share, 'examples', 'plate.py')], env=env)
    return ok and RCS in out, out


def octave(share):
    """build_mex from share/peakmom, then plate and curved."""
    oct_ = shutil.which('octave-cli')
    if not oct_:
        return None, 'octave-cli not found'
    env = {k: v for k, v in os.environ.items() if k != 'PEAKMOM_DLL'}
    ex = os.path.join(share, 'examples')
    ok, out = run([oct_, '--norc', '--quiet', '--eval',
                   f"addpath('{share}'); addpath(build_mex()); addpath('{ex}'); plate; curved"],
                  env=env)
    return ok and RCS in out and 'curved gateway: 1' in out, out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('prefix')
    ap.add_argument('--cache')
    a = ap.parse_args()
    comp = cache_compilers(a.cache) if a.cache else []
    with tempfile.TemporaryDirectory() as tmp:
        prefix = shutil.copytree(a.prefix, os.path.join(tmp, 'peak mom'), symlinks=True)
        sys.exit(1 if failed(prefix, comp) else 0)


def failed(prefix, comp):
    """Run every gateway; the number that fail."""
    share = os.path.join(prefix, 'share', 'peakmom')
    fails = 0
    for name, (ok, out) in (('C, C++, Fortran', compiled(prefix, share, comp)),
                            ('Python', python(prefix, share)),
                            ('Octave', octave(share))):
        print(f'{name:16s} {"skip" if ok is None else "ok" if ok else "FAIL"}')
        if ok is False:
            fails += 1
            print(out[-3000:])
    return fails


if __name__ == '__main__':
    main()
