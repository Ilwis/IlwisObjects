# Runs all tests. The failures are also written to test_results.txt, as they happen, so after a
# crash of the process it still holds the failures up to there.
#   python main_test.py [file pattern, default test_*.py]
import faulthandler
import os
import sys
import unittest
import basetest as bt
import config

faulthandler.enable()   # a crash in the C++ code then still shows which test was running


class Result(unittest.TextTestResult):
    """Puts exceptions and unittest assertions that end a test into the summary and the log."""
    def addError(self, test, err):
        super().addError(test, err)
        bt.recordError('ERROR', test, err)

    def addFailure(self, test, err):
        super().addFailure(test, err)
        bt.recordError('FAIL ', test, err)


pattern = sys.argv[1] if len(sys.argv) > 1 else 'test_*.py'
logPath = os.path.join(bt.HERE, 'test_results.txt')
bt.openLog(logPath)

tests = unittest.TestLoader().discover(bt.HERE, pattern)
result = unittest.TextTestRunner(resultclass=Result).run(tests)

summary = [
    '',
    f'number of checks : {config.testCount}',
    f'number of failed checks : {len(config.fails)}',
    f'number of tests ended by an error : {len(config.errors)}',
    f'number of skipped tests : {len(result.skipped)}',
    '',
]
print('\n'.join(summary))
print(*config.fails, sep='\n')
if config.errors:
    print()
    print(*config.errors, sep='\n')
print('\nwritten to ' + logPath)

bt.writeLog('\n'.join(summary))
bt.writeLog('finished')
bt.closeLog()
sys.exit(0 if result.wasSuccessful() and not config.fails else 1)
