fails = []        # failed checks (BaseTest.isEqual etc.)
errors = []       # tests ended by an exception or a unittest assertion
testCount = 0     # checks done
areaCounts = {}   # checks done per file number (test_40_... -> '40'), for the check ids
log = None        # result file, see basetest.openLog
