# standard imports
import h5py
import os
import pytest
import tempfile
from unittest import mock

# third party imports
from mantid.kernel import FloatTimeSeriesProperty
from mantid.simpleapi import CreateSampleWorkspace, CreateWorkspace, DeleteWorkspace, LoadEmptyInstrument, mtd
import numpy as np
from numpy.testing import assert_array_almost_equal

# package imports
from drtsans.load import __monitor_counts, _filter_by_time_options, _filter_monitor_workspace_by_time, load_events
from drtsans.samplelogs import SampleLogs, periodic_index_log


def test_monitor_counts():
    # Create HDF5 file with empty 'entry' group
    _, filename = tempfile.mkstemp(suffix=".h5")
    f = h5py.File(filename, "w")
    f.create_group("entry")
    f.close()
    # Assert we cannot read monitor counts
    with pytest.raises(RuntimeError) as except_info:
        __monitor_counts(filename)
    assert "does not contain /entry/" in str(except_info.value)
    # Append a monitor entry to the file
    f = h5py.File(filename, "a")
    group = f["entry"].create_group("monitor1")
    data_set = group.create_dataset("total_counts", (1,), dtype="i")
    total_counts = 42
    data_set[0] = total_counts
    f.close()
    # Assert the monitor counts
    assert __monitor_counts(filename) == total_counts
    os.remove(filename)


def _write_monitor_file(
    filename, with_events=True, start_time="2020-01-01T00:00:00.000000000-05:00", offset=None, with_offset=True
):
    """HDF5 file with 6 monitor pulses at 0, 1, ..., 5 s from the ``offset`` time, holding 1, 2, ..., 6 events.

    The ``offset`` attribute of the pulse times is ``start_time`` unless ``offset`` is given, and it is
    omitted when ``with_offset`` is False.
    """
    with h5py.File(filename, "w") as handle:
        handle.create_dataset("entry/start_time", data=[start_time.encode()])
        monitor = handle.create_group("entry/monitor1")
        monitor.create_dataset("total_counts", data=[21], dtype="i")
        if with_events:
            pulses = monitor.create_dataset("event_time_zero", data=np.arange(6, dtype=float))
            if with_offset:
                pulses.attrs["offset"] = (offset or start_time).encode()
            monitor.create_dataset("event_index", data=np.cumsum([0, 1, 2, 3, 4, 5]), dtype="u8")
            monitor.create_dataset("event_time_offset", data=np.zeros(21))


@pytest.mark.parametrize(
    "start, stop, expected",
    [
        (None, None, 21),  # no cutoffs: the total
        (2.0, None, 18),  # pulses at 2, 3, 4, 5 s
        (None, 3.0, 6),  # pulses at 0, 1, 2 s
        (1.0, 4.0, 9),  # pulses at 1, 2, 3 s; the pulse at 4 s is dropped
        (1.5, 2.5, 3),  # pulse at 2 s
        (2.5, 2.9, 0),  # no pulse inside the window
    ],
)
def test_monitor_counts_with_cutoffs(tmp_path, start, stop, expected):
    # Arrange
    filename = str(tmp_path / "monitor.h5")
    _write_monitor_file(filename)
    # Act
    counts = __monitor_counts(filename, filter_by_time_start=start, filter_by_time_stop=stop)
    # Assert
    assert counts == expected


@pytest.mark.parametrize(
    "start_time, offset",
    [
        ("2020-01-01T00:00:00.000000000-05:00", "2020-01-01T00:00:02.000000000-05:00"),  # nanoseconds
        ("2020-01-01T00:00:00.000000-05:00", "2020-01-01T00:00:02.000000-05:00"),  # microseconds
        ("2020-01-01T00:00:00-05:00", "2020-01-01T00:00:02-05:00"),  # zone, no fractional seconds
        ("2020-01-01T00:00:00", "2020-01-01T00:00:02"),  # no zone, no fractional seconds
        ("2020-01-01T00:00:00.5-05:00", "2020-01-01T00:00:02.5-05:00"),  # fractional seconds with a zone
        ("2020-01-01T00:00:00-05:00", "2020-01-01T00:00:02.000000000-05:00"),  # only one has fractional seconds
        ("2020-01-01T00:00:00-05:00", "2020-01-01T07:00:02+02:00"),  # same instant in a different zone
        ("2020-01-01T00:00:00Z", "2020-01-01T00:00:02.000000000Z"),  # UTC designator, only one has fractions
        ("2020-01-01T00:00:00Z", "2020-01-01T00:00:02Z"),  # UTC designator, no fractional seconds
    ],
)
def test_monitor_counts_pulse_times_relative_to_run_start(tmp_path, start_time, offset):
    # Arrange: the pulses are recorded from a time 2 s after the run start, so they lie at 2, 3, ..., 7 s
    filename = str(tmp_path / "monitor.h5")
    _write_monitor_file(filename, start_time=start_time, offset=offset)
    # Act: the pulses at 3 s and 4 s, holding 2 and 3 events, are in the window
    counts = __monitor_counts(filename, filter_by_time_start=3.0, filter_by_time_stop=5.0)
    # Assert
    assert counts == 5


@pytest.mark.parametrize(
    "start_time, offset",
    [
        ("2020-01-01T00:00:00", "2020-01-01T00:00:02Z"),  # only the pulse time offset has a time zone
        ("2020-01-01T00:00:00Z", "2020-01-01T00:00:02"),  # only the run start has a time zone
        ("2020-01-01T00:00:00Z", "not a time"),  # not an ISO-8601 time
    ],
)
def test_monitor_counts_unrelated_time_stamps(tmp_path, start_time, offset):
    # Arrange: the pulse times cannot be related to the run start
    filename = str(tmp_path / "monitor.h5")
    _write_monitor_file(filename, start_time=start_time, offset=offset)
    # Act
    counts = __monitor_counts(filename, filter_by_time_start=3.0, filter_by_time_stop=5.0)
    # Assert: the whole-run total is returned instead of raising
    assert counts == 21


def test_filter_monitor_workspace_by_time_event_workspace():
    # Arrange
    CreateSampleWorkspace(WorkspaceType="Event", NumBanks=1, BankPixelWidth=1, OutputWorkspace="monitors_event")
    # Act
    with mock.patch("drtsans.load.FilterByTime") as mock_filter:
        _filter_monitor_workspace_by_time("monitors_event", 40, None)
    # Assert: the cutoff is given as a float, in seconds
    mock_filter.assert_called_once_with(
        InputWorkspace="monitors_event", OutputWorkspace="monitors_event", StartTime=40.0
    )
    DeleteWorkspace("monitors_event")


def test_filter_monitor_workspace_by_time_histogram_workspace():
    # Arrange: a histogram monitor workspace cannot be filtered by time
    CreateWorkspace(DataX=[0.0, 1.0], DataY=[1.0], OutputWorkspace="monitors_histogram")
    # Act
    with mock.patch("drtsans.load.FilterByTime") as mock_filter, mock.patch("drtsans.load.logger") as mock_logger:
        _filter_monitor_workspace_by_time("monitors_histogram", 40.0, 100.0)
    # Assert: the workspace is left unchanged and a warning is logged
    mock_filter.assert_not_called()
    mock_logger.warning.assert_called_once()
    DeleteWorkspace("monitors_histogram")


def test_filter_monitor_workspace_by_time_without_cutoffs_or_workspace():
    # Act and Assert: nothing is done without cutoffs, or when the workspace does not exist
    with mock.patch("drtsans.load.FilterByTime") as mock_filter:
        _filter_monitor_workspace_by_time("monitors_missing", 40.0, 100.0)
        CreateSampleWorkspace(WorkspaceType="Event", NumBanks=1, BankPixelWidth=1, OutputWorkspace="monitors_event")
        _filter_monitor_workspace_by_time("monitors_event")
    mock_filter.assert_not_called()
    DeleteWorkspace("monitors_event")


def test_monitor_counts_with_numeric_string_cutoffs(tmp_path):
    # Arrange: cutoffs read from a reduction configuration may be strings
    filename = str(tmp_path / "monitor.h5")
    _write_monitor_file(filename)
    # Act: the pulses at 3 s and 4 s, holding 4 and 5 events, are in the window
    counts = __monitor_counts(filename, filter_by_time_start="3.0", filter_by_time_stop="5.0")
    # Assert
    assert counts == 9


def test_monitor_counts_without_offset_attribute(tmp_path):
    # Arrange: without the ``offset`` attribute the pulse times are taken as seconds from the run start
    filename = str(tmp_path / "monitor.h5")
    _write_monitor_file(filename, with_offset=False)
    # Act: the pulses at 3 s and 4 s, holding 4 and 5 events, are in the window
    counts = __monitor_counts(filename, filter_by_time_start=3.0, filter_by_time_stop=5.0)
    # Assert
    assert counts == 9


def test_monitor_counts_without_events(tmp_path):
    # Arrange: the file has the total only, so the cutoffs cannot be applied
    filename = str(tmp_path / "monitor.h5")
    _write_monitor_file(filename, with_events=False)
    # Act
    with mock.patch("drtsans.load.logger") as mock_logger:
        counts = __monitor_counts(filename, filter_by_time_start=1.0)
    # Assert
    assert counts == 21
    mock_logger.warning.assert_called_once()


@pytest.mark.parametrize(
    "ID, time_interval, duration_log",
    [
        ("integerNslices", 1.5, 3600.0),  # period is a multiple of time slice interval
        ("nonIntegerNslices", 8.0, 3600.0),  # ... or it is not
        # duration smaller than (run_end - run_start) due to FilterByTimeStart and/or FilterByTimeStop.
        # This tests the fix for ensuring time slicing uses the actual run duration (run_end - run_start)
        # rather than the filtered duration, which is important for correct log slicing.
        ("filteredDuration", 8.0, 2000.0),
    ],
)
def test_periodic_timeslice_log(temp_workspace_name, ID, time_interval, duration_log):
    # prepare the input workspace

    duration = 3600.0  # actual duration between "run_start" and "run_end"
    time_period = 60.0
    time_offset = 42.0

    workspace = CreateWorkspace(dataX=[1.0], dataY=[42.0], OutputWorkspace=temp_workspace_name())
    sample_logs = SampleLogs(workspace)
    sample_logs.insert("duration", value=duration_log, unit="second")
    sample_logs.insert("run_start", value="2000-01-01T00:00:00", unit="")
    sample_logs.insert("run_end", value="2000-01-01T01:00:00", unit="")

    # insert the periodic log starting 42 seconds after run_start
    # and having values from zero up to period / time_interval - 1
    try:
        run_start = sample_logs.run_start.value
    except AttributeError:
        run_start = sample_logs.start_time.value

    log = periodic_index_log(
        period=time_period,
        interval=time_interval,
        duration=sample_logs.run_duration,
        run_start=run_start,
        offset=time_offset,
        step=1.0,
        name="periodic_log",
    )
    sample_logs.insert(name="periodic_log", value=log)

    sample_logs = SampleLogs(workspace)
    log = sample_logs["periodic_log"]

    # common asserts
    assert "periodic_log" in sample_logs
    assert isinstance(log, FloatTimeSeriesProperty)
    assert log.firstTime().toISO8601String() == "2000-01-01T00:00:42"
    assert log.firstValue() == 0

    # case-wise asserts
    if ID == "integerNslices":
        # there are (duration - offset) / timesliceInterval entries
        assert log.size() == (duration - time_offset) / time_interval
        assert "2000-01-01T00:59:58.5" in log.lastTime().toISO8601String()
        # the last period starts 42 seconds before the end of the run, thus
        assert log.lastValue() == (time_period - time_offset) / time_interval - 1
        # indices range [0 : 60 / 1.5 = 40 : 1]
        assert max(log.value) == (time_period / time_interval) - 1

    elif ID == "nonIntegerNslices" or ID == "filteredDuration":  # filtering should have no effect on time slicing
        n_periods = np.floor((duration - time_offset) / time_period)
        n_intervals_period = np.ceil(time_period / time_interval)
        n_intervals_remainder = np.ceil(((duration - time_offset) % time_period) / time_interval)

        assert log.size() == n_periods * n_intervals_period + n_intervals_remainder
        assert "2000-01-01T00:59:58" in log.lastTime().toISO8601String()
        # and again, [0 : 60 / 8 = 7.5 : 1]
        assert log.lastValue() == np.floor((60 - 42) / 8)
        assert max(log.value) == np.floor(60 / 8)


class TestLoadEvents:
    def test_scale_components(self, temp_workspace_name, tmp_path):
        r"""Test application of Mantid algorithm ScaleInstrumentComponent inside src.drtsans.load.load_events

        Create an empty instrument workspace for each instrument, then mock all the necessary
        functions used in load_events() so that steps carrying out the loading of the event data
        ends up returning the empty instrument workspace.
        After that, apply ScaleInstrumentComponent to the workspace.
        After that, mock all other functions used in load_events(). The effect of these functions is not
        relevant to this test.
        """
        workspace = temp_workspace_name()
        scalings = {"detector1": [1.1, 1.2, 1.3]}

        # mock various functions used in load_events that are not relevant to this test
        with (
            mock.patch("drtsans.load.LoadEventNexus") as mock_load_event_nexus,
            mock.patch("drtsans.load.LoadEventAsWorkspace2D") as mock_load_event_as_workspace2d,
            mock.patch("drtsans.load.__monitor_counts") as mock_monitor_counts,
            mock.patch("drtsans.geometry.sample_detector_distance") as mock_sample_detector_distance,
        ):
            mock_monitor_counts.return_value = 42
            mock_sample_detector_distance.return_value = 0.42

            for instrument in ["CG2", "CG3", "EQSANS"]:
                # create empty file `runfile` only to fool the functionality inside load_events() that
                # verifies the existence of the input event data file
                runfile = tmp_path / f"{instrument}_12345.nxs.h5"
                runfile.touch()
                LoadEmptyInstrument(InstrumentName=instrument, OutputWorkspace=workspace)
                mock_load_event_nexus.return_value = None
                mock_load_event_as_workspace2d.return_value = None
                load_events(run=str(runfile), scale_components=scalings, output_workspace=workspace)

                # check that the scalings [1.1, 1.2, 1.3] have been applied to panel 'detector1'
                compInfo = mtd[workspace].componentInfo()
                detectors = compInfo.detectorsInSubtree(compInfo.indexOfAny("detector1"))
                step_size = int(len(detectors) / 10)  # check 10 detectors only
                for i in range(0, len(detectors), step_size):
                    detector_id = detectors[i]
                    assert_array_almost_equal(compInfo.scaleFactor(int(detector_id)), scalings["detector1"])


@pytest.mark.parametrize(
    "start, stop, expected",
    [
        (None, None, {}),
        (40, 100, {"StartTime": 40.0, "StopTime": 100.0}),
        (None, 100, {"StopTime": 100.0}),
        (40.5, None, {"StartTime": 40.5}),
    ],
)
def test_filter_by_time_options(start, stop, expected):
    options = _filter_by_time_options(start, stop)
    assert options == expected
    assert all(isinstance(value, float) for value in options.values())  # integers would be read as nanoseconds


@pytest.mark.parametrize(
    "start, stop",
    [
        (None, 0),  # Mantid takes a stop time of zero as the end of the run
        (None, -5.0),
        (None, "0"),
        (40.0, 40.0),
        (40.0, 10.0),
        ("40", "10"),
    ],
)
def test_filter_by_time_options_invalid_stop(start, stop):
    # Act and Assert: a stop that is not positive, or not greater than the start, is rejected
    with pytest.raises(ValueError, match="FilterByTimeStop"):
        _filter_by_time_options(start, stop)


def test_load_events_rejects_invalid_time_cutoffs():
    # Act and Assert: the cutoffs are validated before any data is loaded
    with mock.patch("drtsans.load.LoadEventAsWorkspace2D") as mock_load:
        with pytest.raises(ValueError, match="FilterByTimeStop"):
            load_events(run="CG2_9166", FilterByTimeStart=40.0, FilterByTimeStop=0.0)
    mock_load.assert_not_called()


if __name__ == "__main__":
    pytest.main([__file__])
