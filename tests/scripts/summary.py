#!/usr/bin/env python3
"""One line per JUnit report in a logs folder (passed, failed, skipped), then the jobs that failed (their LSF logs)
and the failed tests. tests/scripts/run_tests.sh runs it when every test job has ended:

    python3 tests/scripts/summary.py tests/logs/<run>
"""

import sys
import xml.etree.ElementTree as ET
from pathlib import Path


def main(folder):
    folder = Path(folder)
    failed, total_failed = [], 0
    for report in sorted(folder.glob("*.xml")):
        counts = dict(tests=0, failures=0, errors=0, skipped=0)
        for suite in ET.parse(report).getroot().iter("testsuite"):
            for key in counts:
                counts[key] += int(float(suite.get(key, 0)))
            for case in suite.iter("testcase"):
                if case.find("failure") is not None or case.find("error") is not None:
                    failed.append(f"{report.stem}: {case.get('classname', '')} {case.get('name')}".strip())
        bad = counts["failures"] + counts["errors"]
        total_failed += bad
        print(f"{report.stem:16} {counts['tests'] - bad - counts['skipped']:4} passed {bad:4} failed "
              f"{counts['skipped']:4} skipped")
    for log in sorted(folder.glob("*.log")):
        text = log.read_text(errors="replace")
        if "Exited with exit code" in text or "TERM_" in text:
            print(f"job failed: {log.name}")
            total_failed += 1
    for name in failed:
        print(f"FAILED {name}")
    print("all passed" if total_failed == 0 else f"{total_failed} failures")
    return 1 if total_failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "tests/logs"))
