from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from mango_chiapet.run_log import RunLog
from run_history import records


class RunLogTests(unittest.TestCase):
    def test_tool_version(self):
        cases = (
            (
                "warning before version",
                "echo 'startup warning' >&2\necho\necho 'tool 1.2'\necho details",
                "tool 1.2",
            ),
            ("version on stderr", "echo '  '\necho 'tool 1.2' >&2", "tool 1.2"),
            ("empty output", "exit 0", None),
            ("failed probe", "echo 'unavailable' >&2\nexit 1", None),
        )
        with TemporaryDirectory() as tmp:
            program = Path(tmp) / "tool"
            path = Path(tmp) / "sample.mango.log"
            for case, script, expected in cases:
                with self.subTest(case=case):
                    program.write_text("#!/bin/sh\n" + script + "\n")
                    program.chmod(0o755)
                    with path.open("w") as stream:
                        log = RunLog(stream, "stage4")
                        with log.tool_stderr(str(program), "call peaks"):
                            pass
                    self.assertEqual(
                        [row["version"] for row in records(path, "tool")], [expected]
                    )
