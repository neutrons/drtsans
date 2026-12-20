import pytest
from unittest.mock import Mock, patch
import numpy as np
from mantid.simpleapi import AddSampleLog, CreateWorkspace, DeleteWorkspace, mtd
from drtsans.load import sum_data
from drtsans.tof.eqsans.blocked_beam import subtract_blocked_beam


@pytest.fixture
def sample_workspace():
    """Create a sample input workspace"""
    CreateWorkspace(DataX=[1, 2, 3, 4, 5], DataY=[10, 20, 30, 40], DataE=[1, 1, 1, 1], OutputWorkspace="test_input_ws")
    yield "test_input_ws"
    if "test_input_ws" in mtd:
        DeleteWorkspace("test_input_ws")


@pytest.fixture
def blocked_beam_workspace():
    """Create a blocked beam raw workspace"""
    CreateWorkspace(
        DataX=[1, 2, 3, 4, 5], DataY=[2, 3, 4, 5], DataE=[0.5, 0.5, 0.5, 0.5], OutputWorkspace="blocked_beam_raw_histo"
    )
    yield "blocked_beam_raw_histo"
    for ws_name in ["blocked_beam_raw_histo", "blocked_beam_processed_histo"]:
        if ws_name in mtd:
            DeleteWorkspace(ws_name)


@pytest.fixture
def blocked_beam_mock():
    """Create a mock blocked_beam object"""
    blocked_beam = Mock()
    blocked_beam.data = "blocked_beam_raw_histo"
    return blocked_beam


@patch("drtsans.tof.eqsans.blocked_beam.subtract_dark_current")
@patch("drtsans.tof.eqsans.blocked_beam.normalize_by_flux")
@patch("drtsans.tof.eqsans.blocked_beam.subtract_background")
def test_processes_blocked_beam_workspace_first_time(
    mock_subtract_bg, mock_normalize, mock_subtract_dc, sample_workspace, blocked_beam_workspace, blocked_beam_mock
):
    """Test that blocked beam workspace is cloned and processed when it doesn't exist"""
    flux = Mock()
    subtract_blocked_beam(
        input_workspace=sample_workspace, blocked_beam=blocked_beam_mock, flux_method="proton charge", flux=flux
    )

    assert "blocked_beam_processed_histo" in mtd
    mock_normalize.assert_called_once_with("blocked_beam_processed_histo", flux, method="proton charge")
    mock_subtract_dc.assert_not_called()
    mock_subtract_bg.assert_called_once()


@patch("drtsans.tof.eqsans.blocked_beam.normalize_by_flux")
@patch("drtsans.tof.eqsans.blocked_beam.subtract_background")
def test_reuses_existing_processed_workspace(
    mock_subtract_bg, mock_normalize, sample_workspace, blocked_beam_workspace, blocked_beam_mock
):
    """Test that existing processed workspace is reused without reprocessing"""
    CreateWorkspace(
        DataX=[1, 2, 3, 4, 5],
        DataY=[1, 1, 1, 1],
        DataE=[0.1, 0.1, 0.1, 0.1],
        OutputWorkspace="blocked_beam_processed_histo",
    )
    flux = Mock()
    subtract_blocked_beam(
        input_workspace=sample_workspace, blocked_beam=blocked_beam_mock, flux_method="proton charge", flux=flux
    )

    mock_normalize.assert_not_called()
    mock_subtract_bg.assert_called_once()


@patch("drtsans.tof.eqsans.blocked_beam.subtract_dark_current")
@patch("drtsans.tof.eqsans.blocked_beam.normalize_by_flux")
@patch("drtsans.tof.eqsans.blocked_beam.subtract_background")
def test_processes_with_dark_current(
    mock_subtract_bg, mock_normalize, mock_subtract_dc, sample_workspace, blocked_beam_workspace, blocked_beam_mock
):
    """Test that dark current is subtracted when provided"""
    dark_current = Mock()
    dark_current.data = "dark_current_ws"
    flux = Mock()

    subtract_blocked_beam(
        input_workspace=sample_workspace,
        blocked_beam=blocked_beam_mock,
        flux_method="proton charge",
        flux=flux,
        dark_current=dark_current,
    )
    mock_subtract_dc.assert_called_once_with("blocked_beam_processed_histo", "dark_current_ws")

    mock_normalize.assert_called_once()
    mock_subtract_bg.assert_called_once()


@pytest.mark.parametrize("flux_method", [None, "time"])
def test_raises_error_when_flux_method_is_invalid(
    sample_workspace, blocked_beam_workspace, blocked_beam_mock, flux_method
):
    """Test that ValueError is raised when flux_method is None or 'time' with blocked beam"""
    with pytest.raises(ValueError, match="subtract_blocked_beam requires a valid flux normalization method"):
        subtract_blocked_beam(
            input_workspace=sample_workspace, blocked_beam=blocked_beam_mock, flux_method=flux_method, flux=None
        )


def test_skips_subtraction_when_blocked_beam_is_none(sample_workspace):
    """Test that subtraction is skipped when blocked_beam is None"""
    # This should not raise any errors
    subtract_blocked_beam(
        input_workspace=sample_workspace, blocked_beam=None, flux_method="proton charge", flux=Mock()
    )


def test_skips_subtraction_when_blocked_beam_data_is_none(sample_workspace):
    """Test that subtraction is skipped when blocked_beam.data is None"""
    blocked_beam = Mock()
    blocked_beam.data = None
    # This should not raise any errors
    subtract_blocked_beam(
        input_workspace=sample_workspace, blocked_beam=blocked_beam, flux_method="proton charge", flux=Mock()
    )


def test_multi_run_blocked_beam_is_normalized_by_the_summed_proton_charge(tmp_path):
    """Runs summed like the loader sums them are normalized by the sum of their proton charges"""
    x = [1, 2, 3, 4, 5]
    counts = {"bb_run_1": ([10.0, 20.0, 30.0, 40.0], 2.0), "bb_run_2": ([5.0, 15.0, 25.0, 35.0], 3.0)}
    for name, (y, charge) in counts.items():
        CreateWorkspace(DataX=x, DataY=y, DataE=np.sqrt(y), UnitX="Wavelength", OutputWorkspace=name)
        AddSampleLog(Workspace=name, LogName="gd_prtn_chrg", LogText=str(charge), LogType="Number")
    # flat flux of value one over a range wider than the data, in the format read by LoadAscii
    flux_file = tmp_path / "flat_flux.txt"
    flux_file.write_text("".join(f"{wavelength}\t1.0\t0.0\n" for wavelength in range(0, 7)))
    sample_y, sample_e = np.array([100.0, 200.0, 300.0, 400.0]), np.array([3.0, 4.0, 5.0, 6.0])
    CreateWorkspace(DataX=x, DataY=sample_y, DataE=sample_e, UnitX="Wavelength", OutputWorkspace="bb_sample")
    try:
        merged = sum_data(["bb_run_1", "bb_run_2"], output_workspace="bb_multirun_raw_histo")
        blocked_beam = Mock()
        blocked_beam.data = "bb_multirun_raw_histo"

        subtract_blocked_beam(
            input_workspace="bb_sample", blocked_beam=blocked_beam, flux_method="proton charge", flux=str(flux_file)
        )

        total_counts = np.array([15.0, 35.0, 55.0, 75.0])
        normalized = total_counts / (2.0 + 3.0)
        normalized_error = np.sqrt(total_counts) / (2.0 + 3.0)
        assert merged.getRun().getProperty("gd_prtn_chrg").value == pytest.approx(5.0)
        assert mtd["bb_sample"].y(0) == pytest.approx(sample_y - normalized)
        assert mtd["bb_sample"].e(0) == pytest.approx(np.sqrt(sample_e**2 + normalized_error**2))
    finally:
        for name in ["bb_run_1", "bb_run_2", "bb_sample", "bb_multirun_raw_histo", "bb_multirun_processed_histo"]:
            if name in mtd:
                DeleteWorkspace(name)
