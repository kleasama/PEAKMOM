"""Test helper: one run for each set of arguments of a script's run(), shared by the tests of a class."""
import functools
import inspect
from unittest import mock


def share(case, module):
    """Call in setUpClass: until the class ends, module.run computes a set of arguments once, then gives a copy of the
    result.  The key holds every argument but threads (results are bitwise equal in the thread count)."""
    run, kept = module.run, {}
    sig = inspect.signature(run)

    @functools.wraps(run)
    def once(*a, **kw):
        q = sig.bind(*a, **kw)
        q.apply_defaults()
        key = tuple((n, tuple(v) if isinstance(v, list) else v) for n, v in q.arguments.items() if n != 'threads')
        if key not in kept:
            kept[key] = run(*a, **kw)
        r = kept[key]
        return dict(r) if isinstance(r, dict) else [dict(v) for v in r]
    p = mock.patch.object(module, 'run', once)
    p.start()
    case.addClassCleanup(p.stop)
