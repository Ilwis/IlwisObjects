# Runs test_80_operations.py so that an operation that crashes the process (a C++ crash can't be
# caught in Python) doesn't stop the run: the crashing test is noted, and the run is restarted
# with it skipped. At the end the crashes are listed with the normal unittest results, and written to
# known_crashes.txt, which other runs (main_test.py) skip. Known crashes are retried each time.
#   python run_operation_tests.py [extra unittest arguments]
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
STARTED = re.compile(r'^(test_\w+) \(test_80_operations\.')


def main():
    crashed = []
    while True:
        env = dict(os.environ, ILWIS_SKIP_TESTS=','.join(crashed), ILWIS_RETRY_CRASHES='1')
        proc = subprocess.run([sys.executable, '-X', 'faulthandler', '-m', 'unittest', '-v',
                               'test_80_operations'] + sys.argv[1:],
                              cwd=HERE, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, errors='replace')
        output = proc.stdout
        if re.search(r'^Ran \d+ tests? in', output, re.M):
            break
        last = None
        for line in output.splitlines():
            m = STARTED.match(line)
            if m:
                last = m.group(1)
        if last is None or last in crashed:
            print(output)
            print('run_operation_tests: the test process stopped outside a test', file=sys.stderr)
            return 2
        crashed.append(last)
        print('CRASH in %s, rerunning without it' % last, flush=True)

    print(output)
    if crashed:
        print('Tests that crashed the process (%d):' % len(crashed))
        for name in crashed:
            print('  ' + name)
    # other test runs (main_test.py) skip these, so a crash doesn't end the whole run
    with open(os.path.join(HERE, 'known_crashes.txt'), 'w') as f:
        f.write('# Written by run_operation_tests.py: tests that crash the process; other runs skip them.\n')
        f.writelines(name + '\n' for name in crashed)
    return 1 if crashed or proc.returncode else 0


if __name__ == '__main__':
    sys.exit(main())
