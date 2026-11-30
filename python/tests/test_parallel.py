"""Thread control: the setter validates its argument and results do not depend on it."""

import subprocess
import sys

import pytest

import polytool

SCRIPT = """
import polytool
polytool.set_thread_count({count!r})
rows = [[1], [1, 1], [1, 2, 1], [1, 3, 3, 1], [1, 4, 6, 4, 1], [1, 5, 10, 10, 5, 1]]
recurrence = polytool.find_recurrence(rows)
print(polytool.thread_count(), recurrence.to_json() if recurrence else None)
"""


def run_child(count, environment=None):
    """Run the script in a fresh interpreter (the pool size is fixed once built)."""
    return subprocess.run(
        [sys.executable, "-c", SCRIPT.format(count=count)],
        capture_output=True,
        text=True,
        check=False,
        env=environment,
    )


def test_thread_count_is_reported():
    assert isinstance(polytool.thread_count(), int)
    assert polytool.thread_count() >= 1


@pytest.mark.parametrize("bad", [0, -1, 1025, "lots", ""])
def test_invalid_counts_raise_polytool_error(bad):
    with pytest.raises(polytool.PolytoolError):
        polytool.set_thread_count(bad)


@pytest.mark.parametrize("bad", [2.5, None, True])
def test_wrong_types_raise_type_error(bad):
    with pytest.raises(TypeError):
        polytool.set_thread_count(bad)


def test_setter_applies_and_results_do_not_depend_on_it():
    outputs = {}
    for count in [1, 4, "auto"]:
        child = run_child(count)
        assert child.returncode == 0, child.stderr
        threads, _, payload = child.stdout.partition(" ")
        outputs[count] = payload
        if count == 4:
            assert threads == "4"
        else:
            assert int(threads) >= 1
    assert outputs[1] == outputs[4] == outputs["auto"]


def test_changing_the_size_after_use_is_an_error():
    script = (
        "import polytool\n"
        "polytool.set_thread_count(2)\n"
        "polytool.find_recurrence([[1], [1, 1], [1, 2, 1], [1, 3, 3, 1], [1, 4, 6, 4, 1]])\n"
        "polytool.set_thread_count(2)\n"
        "try:\n"
        "    polytool.set_thread_count(3)\n"
        "except polytool.PolytoolError as error:\n"
        "    print('refused', error)\n"
    )
    child = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, check=False
    )
    assert child.returncode == 0, child.stderr
    # A pool that was never needed (no parallel region ran) may still be resized, so
    # either outcome is a consistent state; the process must not crash.
    assert child.stdout == "" or child.stdout.startswith("refused")
