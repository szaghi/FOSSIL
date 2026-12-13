#!/usr/bin/env python3
"""Check that each regression verdict has an adjacent non-zero failure guard."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Iterator

# Keep quoted strings intact when removing comments and splitting statements.
TOKENS = re.compile(r"""'(?:[^']|'')*'|"(?:[^"]|"")*"|!.*|\S""")
OUTPUT = re.compile(r"""^(?:print|write).*?(['"])Are all tests passed\? *\1,(.+)$""")
GUARD = re.compile(r"if\((.*)\)(?:error)?stop[1-9][0-9]*")
SIMPLE_VERDICT = re.compile(r"(?:[a-z]\w*|all\([a-z]\w*\))")
EQUALITY_TESTS = re.compile(r"\w+==\w+(?:\.and\.\w+==\w+)*")
TIMING_ONLY = {"fossil_test_pool_speedup.f90", "fossil_test_refactor_bench.f90"}


def statements(source: str) -> Iterator[tuple[int, str]]:
    """Yield the start line and compact text of each free-form statement."""
    pending: list[str] = []
    first_line = 0
    for line_number, line in enumerate(source.splitlines(), start=1):
        tokens = [
            token if token.startswith(("'", '"')) else token.lower()
            for token in TOKENS.findall(line)
            if not token.startswith("!")
        ]
        if not tokens:
            continue
        if pending and tokens[0] == "&":
            tokens.pop(0)
        continued = bool(tokens and tokens[-1] == "&")
        if continued:
            tokens.pop()
        for token in tokens:
            if not pending:
                first_line = line_number
            if token == ";":
                if pending:
                    yield first_line, "".join(pending)
                    pending.clear()
            else:
                pending.append(token)
        if pending and not continued:
            yield first_line, "".join(pending)
            pending.clear()
    if pending:
        yield first_line, "".join(pending)


def strip_outer_parentheses(expression: str) -> str:
    """Remove redundant parentheses that enclose the entire expression."""
    while expression.startswith("(") and expression.endswith(")"):
        depth = 0
        for index, character in enumerate(expression):
            depth += (character == "(") - (character == ")")
            if depth == 0:
                break
        if index != len(expression) - 1:
            break
        expression = expression[1:-1]
    return expression


def rejects_false(expression: str, statement: str) -> bool:
    """Recognize the adjacent guard forms used in the regression suite."""
    match = GUARD.fullmatch(statement)
    if match is None:
        return False

    condition = strip_outer_parentheses(match[1])
    if condition.startswith(".not."):
        operand = condition[len(".not.") :]
        # A compound condition must be grouped so .not. applies to the whole verdict.
        unwrapped = strip_outer_parentheses(operand)
        return unwrapped == expression and (
            operand != unwrapped or SIMPLE_VERDICT.fullmatch(expression) is not None
        )

    # Some existing tests express the complement of a conjunction of equalities.
    return EQUALITY_TESTS.fullmatch(
        expression
    ) is not None and condition == expression.replace("==", "/=").replace(
        ".and.", ".or."
    )


def main() -> int:
    """Report each verdict site without a matching failure guard."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "source_dir",
        type=Path,
        nargs="?",
        default=Path(__file__).resolve().parents[1] / "src/tests",
        help="directory containing top-level regression sources",
    )
    source_dir: Path = parser.parse_args().source_dir
    computed_programs = exceptions = failures = 0

    for path in sorted(source_dir.glob("*.f90")):
        code = list(statements(path.read_text(encoding="utf-8")))
        computed = False
        for index, (line_number, statement) in enumerate(code):
            verdict = OUTPUT.fullmatch(statement)
            if verdict is None:
                continue
            expression = strip_outer_parentheses(verdict[2])
            if expression == ".true." and path.name in TIMING_ONLY:
                exceptions += 1
                continue
            computed = True
            following = code[index + 1][1] if index + 1 < len(code) else ""
            if not rejects_false(expression, following) or expression == ".true.":
                print(
                    f"{path}:{line_number}: verdict needs a matching non-zero failure guard",
                    file=sys.stderr,
                )
                failures += 1
        computed_programs += computed

    print(
        f"{computed_programs} computed-verdict programs, {exceptions} timing-only verdicts, {failures} missing guards"
    )
    return int(failures > 0 or computed_programs == 0)


if __name__ == "__main__":
    sys.exit(main())
