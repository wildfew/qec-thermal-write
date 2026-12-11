"""Run the finite checks in isolated interpreters and compare their output."""

import difflib
from pathlib import Path
import subprocess
import sys


CHECKS = (
    "verify_unknown_write",
    "audit_polymer_sampling",
    "audit_bdl_blocks",
    "audit_independent_checks",
)


def main():
    code = Path(__file__).resolve().parent
    root = code.parent
    for name in CHECKS:
        script = code / f"{name}.py"
        reference = root / "results" / f"{name}.txt"
        completed = subprocess.run(
            [sys.executable, "-I", "-B", str(script)],
            cwd=root,
            capture_output=True,
            encoding="utf-8",
        )
        if completed.stderr:
            print(completed.stderr, file=sys.stderr, end="")
        if completed.returncode:
            print(completed.stdout, end="")
            return completed.returncode

        expected = reference.read_text(encoding="utf-8")
        if completed.stdout != expected:
            diff = difflib.unified_diff(
                expected.splitlines(keepends=True),
                completed.stdout.splitlines(keepends=True),
                fromfile=f"results/{reference.name}",
                tofile=f"output of code/{script.name}",
            )
            sys.stderr.writelines(diff)
            return 1

        print(completed.stdout, end="")

    print(f"All {len(CHECKS)} checks passed and matched their reference output.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
