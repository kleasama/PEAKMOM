"""Gate: only the named tests may skip.

    python skips.py test.xml [NAME | NAME:N ...]   test.xml: JUnit file of make test (kernel/build/<preset>)

NAME: the whole suite skips (exit code 77).  NAME:N: N cases inside a Python suite skip.  Exit 1 on a
skip that is not named, and on a name that did not skip.
"""
import re
import sys
import xml.etree.ElementTree as ET


def skipped(path):
    """(names in the form of the arguments, number of tests) of a JUnit file."""
    out, tests = set(), ET.parse(path).getroot().findall('testcase')
    for t in tests:
        n = re.findall(r'^(?:OK|FAILED) \(.*\bskipped=(\d+)', t.findtext('system-out') or '', re.M)
        if t.find('skipped') is not None or t.get('status') == 'notrun':
            out.add(t.get('name'))
        elif n:
            out.add(f"{t.get('name')}:{sum(map(int, n))}")
    return out, len(tests)


def main(argv):
    got, n = skipped(argv[0])
    want = set(argv[1:])
    for s in sorted(got - want):
        print('skipped, not named:', s)
    for s in sorted(want - got):
        print('named, not skipped:', s)
    print(f'{n} tests, {len(got)} with skips')
    return 0 if n and got == want else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
