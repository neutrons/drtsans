import pytest
from mantid.simpleapi import CreateWorkspace, mtd

from drtsans.tof.eqsans.reduction_api import remove_workspaces

PREFIX = "bb_test"
INSTRUMENT = "EQSANS"


def _name(run_string):
    return f"{PREFIX}_{INSTRUMENT}_{run_string}_raw_histo"


def _register(*run_strings):
    """Register dummy workspaces named as the loader names them, and return their names."""
    names = []
    for run_string in run_strings:
        name = _name(run_string)
        CreateWorkspace(DataX=[0, 1], DataY=[1], OutputWorkspace=name)
        names.append(name)
    return names


@pytest.fixture(autouse=True)
def clean_workspaces():
    yield
    for name in list(mtd.getObjectNames()):
        if name.startswith(PREFIX):
            mtd.remove(name)


def _remove(reduction_config, extra_run_numbers):
    remove_workspaces(reduction_config, INSTRUMENT, PREFIX, "1", "2", extra_run_numbers)


@pytest.mark.parametrize(
    "blocked_beam",
    ["188984", "112345,112346", "112345, 112346", "112345,112346,112347"],
    ids=["single", "comma", "comma-space", "range-expanded"],
)
def test_blocked_beam_removed_by_raw_run_string(blocked_beam):
    (blocked_beam_ws,) = _register(blocked_beam)
    (unrelated_ws,) = _register("999")

    _remove({"blockedBeamRunNumber": blocked_beam}, [blocked_beam])

    assert blocked_beam_ws not in mtd
    assert unrelated_ws in mtd


def test_multi_run_blocked_beam_does_not_raise_in_the_reduction_config():
    # the reduction configuration carries the runs in blockedBeamRunNumber; only extra_run_numbers names workspaces
    (blocked_beam_ws,) = _register("112345, 112346")

    _remove({"blockedBeamRunNumber": "112345, 112346"}, ["112345, 112346"])

    assert blocked_beam_ws not in mtd


@pytest.mark.parametrize("blocked_beam", [None, "", "missing"], ids=["none", "empty", "absent-key"])
def test_blocked_beam_not_configured(blocked_beam):
    (unrelated_ws,) = _register("999")
    config = {} if blocked_beam == "missing" else {"blockedBeamRunNumber": blocked_beam}

    _remove(config, [])

    assert unrelated_ws in mtd


def test_background_and_empty_runs_with_comma_strings_are_removed():
    background_ws, empty_ws = _register("2, 3", "4,5")

    _remove({}, ["2, 3", "4,5"])

    assert background_ws not in mtd
    assert empty_ws not in mtd


def test_dark_current_single_file_is_still_removed():
    (dark_current_ws,) = _register("1234")

    _remove({"darkFileName": "EQSANS_1234.nxs.h5"}, [])

    assert dark_current_ws not in mtd
