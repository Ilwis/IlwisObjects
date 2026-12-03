# Tests of the ilwis Python package

To test a package the build made, without installing it (otherwise skip this):

    set ILWIS_PACKAGE_DIR=D:\projects\io_qt_wrapper\output\msvcx64_\release\ilwispy

| command | what it does |
|---|---|
| `python main_test.py [pattern]` | all tests, or the files matching pattern, e.g. `"test_4*.py"` (operations in `known_crashes.txt` are skipped) |
| `python run_operation_tests.py` | the operation tests, surviving operations that crash the process; updates `known_crashes.txt` |
| `python coverage_report.py [--no-run]` | runs both (or reuses the last run's `apicoverage.json`) and writes `coverage_report.md`, see below |
| `python opinventory.py` | lists the operations in the C++ sources with flags R(egistered) B(uilt: in the .pro) S(hipped: plugin in the package) |
| `python gen_operation_cases.py` | adds generated cases to `operation_cases.py` for operations that have none |

## Results
Every check prints one line: `<id> <message> SUCCESS|FAIL`. The id is `<file number>.<check number>`,
e.g. `40.012` is the 12th check in `test_40_...`; ids shift when checks are added. A failed check also
prints what it got and expected. At the end come the failed checks, then the tests that an exception (or a
unittest assertion, as in `test_80`) ended. `main_test.py` writes the failures to `test_results.txt` as
they happen; a file without the closing summary means the process crashed (the crash traceback is on
the console).

## Coverage report
`coverage_report.md` lists:
- the operations of the package no test runs;
- syntax variants (overloads) no `ilwis.do` call matches by its number of arguments;
- operations whose golden files only record the kind of result (`{"type": "Object"}`), i.e. are hardly checked;
- the operations in the C++ sources (every class whose `createMetadata()` names `ilwis://operations/<name>`,
  found by `opinventory.py`). In scope are the registered ones in the `.pro` of a plugin in the package;
  any of those missing from the package is listed. Out of scope for now, listed by name only: operations
  whose registration is commented out (not finished), sources not in a `.pro`, plugins not in the package.
  Also names implemented in more than one plugin;
- per class the API functions no test calls.

## Hand-written tests
`test_01` … `test_70`: tests of specific behaviour, with the helpers in `basetest.py`:

- checks: `isEqual(got, expected, msg)` (floats equal up to rounding), `isAlmostEqualNum`,
  `isAlmostEqualEnvelope`, `isTrue`/`isFalse`, `isEqualArray` (numpy arrays, e.g. from `rasterArray(rc)`),
  `checkPixels(rc, label, [((x, y, z), value), ...], delta=None)`;
- wrong input: `expectIlwisError(ilwis.do, "op", arg1, ..., msg=...)` must raise an ILWIS exception;
  `expectError(IndexError, func, args..., msg=...)` for other exceptions;
- test objects: `createSmallNumericRaster1Layer`, `createSmallNumericRaster3Layers`,
  `createSmallThematicRaster1Layer`, `createTestTable`, `createKeyedTestTable` (rows in `TEST_TABLE_ROWS`,
  `KEYED_TABLE_ROWS`), `createFeatureCoverage`, ...

A test class derives from `bt.BaseTest`; the header line (`module ==> test`) is printed automatically.

`test_04_juliantime.py` tests JulianTime (`Ilwis::Time`, julian day 0 = 1 January 4713 BC noon) through
what python sees of it: `TimeInterval.min()/max()` are julian day numbers, `contains("ISO text")` runs
the ISO 8601 parser and `str()` the formatting (BC years are historical: `-4713`, no year 0); dates
before 1582-10-15 are in the Julian calendar. Times are kept to the centisecond.

`test_12_pixeliterator.py` walks a coded raster (pixel value = x + 100 y + 10000 z) with boxes, the XYZ
and ZXY flows and polygons. Python's linear positions (`int(pi)`, `pi[n]`) count from the box's upper
corner in the flow order; box bounds are inclusive; `pi.end()` is one beyond the last reachable pixel.

## Operation tests (`test_80_operations.py`)
Data driven. `operation_cases.py` lists, per operation, the arguments to call `ilwis.do` with.
`F.<name>` there is a test object from `fixtures.py`. `TODO(...)` marks an argument the generator couldn't
guess; such a case is skipped until it is filled in.

- **Golden files.** The first time a case runs, its result is saved as `golden/<op>__<n>.json` and the case
  is reported as skipped ("new golden written"). Check that file: from then on it is the expected result.
  If a change in behaviour is intended, run with `ILWIS_UPDATE_GOLDEN=1` to overwrite the differing
  golden files, and review the diff before committing.
- **One test per case.** `test_<op>__<n>` runs case n, so a case that crashes the process only takes
  itself out (see `known_crashes.txt`).
- **Invalid input.** `test_<op>__invalid` runs the first case with the name of a nonexistent object in
  place of its first raster, table or feature coverage. The operation must raise an ILWIS exception.
  (Empty objects such as `ilwis.Table()` are valid input, so they aren't used for this.)
