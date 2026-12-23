"""Manual EQSANS validation of a reduction with several blocked-beam runs (IPTS-37618).

Run this test explicitly with::

    pixi run pytest -vv -m mount_eqsans tests/manual/test_blocked_beam_multiple_runs_eqsans.py

The blocked-beam runs 188984, 186057 and 186173 share the wavelength (2.5 A), detector distance and chopper
settings. The runs are too large for the data repository, so the test requires the SNS mount. It checks that
``load_all_files`` accepts the three runs, and that the merged blocked-beam workspace has the counts and proton
charge that are the sums of the single-run values, so that the normalization by proton charge uses the summed charge.
"""

from pathlib import Path

import pytest
from mantid.api import mtd
from mantid.kernel import amend_config

from drtsans.redparams import reduction_parameters
from drtsans.tof.eqsans import load_all_files

DATA_DIRECTORY = Path("/SNS/EQSANS/IPTS-37618/nexus")
BLOCKED_BEAM_RUNS = ("188984", "186057", "186173")
PREFIX = "MANUAL_EQSANS_BLOCKED_BEAM"


def _reduction_input(blocked_beam: str, output_directory: Path) -> dict:
    """Water reduction settings of tests/manual/test_prepare_sensitivities_eqsans_water.py, without the sensitivity."""
    return {
        "instrumentName": "EQSANS",
        "iptsNumber": "37618",
        "outputFileName": "blocked_beam_multiple_runs",
        "sample": {"runNumber": "188982", "thickness": 0.1, "transmission": {"runNumber": "188974", "value": ""}},
        "beamCenter": {"runNumber": "188969"},
        "dataDirectories": str(DATA_DIRECTORY),
        "configuration": {
            "outputDir": str(output_directory),
            "instrumentConfigurationDir": "/SNS/EQSANS/shared/instrument_configuration",
            "cutTOFmin": 1650.0,
            "cutTOFmax": 3150.0,
            "wavelengthStep": 0.1,
            "wavelengthStepType": "constant Delta lambda",
            "sampleOffset": 285.0,
            "useDetectorOffset": True,
            "detectorOffset": 66.714,
            "useDefaultMask": False,  # the merged and single-run workspaces are compared without masking
            "normalization": "Total charge",
            "numQBins": 100,
            "blockedBeamRunNumber": blocked_beam,
            "beamFluxFileName": "/SNS/EQSANS/shared/NeXusFiles/EQSANS/2026B_mp/bl6_flux_2026B_aug_rebinned.txt",
        },
    }


def _load_blocked_beam(blocked_beam: str, output_directory: Path) -> tuple[float, float]:
    """Load through load_all_files and return the total counts and the proton charge of the blocked beam."""
    reduction_input = reduction_parameters(_reduction_input(blocked_beam, output_directory), validate=True)
    loaded = load_all_files(reduction_input, prefix=PREFIX)
    blocked_beam_ws = loaded.blocked_beam.data
    assert str(blocked_beam_ws) == f"{PREFIX}_EQSANS_{blocked_beam}_raw_histo"
    counts = float(blocked_beam_ws.extractY().sum())
    return counts, float(blocked_beam_ws.getRun().getProperty("gd_prtn_chrg").value)


@pytest.mark.mount_eqsans
def test_blocked_beam_with_several_runs(has_sns_mount, tmp_path):
    """The three blocked-beam runs load together, and their counts and proton charges add up."""
    if not has_sns_mount or not DATA_DIRECTORY.is_dir():
        pytest.skip("SNS EQSANS data mount is not available")
    required_files = [*BLOCKED_BEAM_RUNS, "188982", "188969", "188974"]
    missing_runs = [run for run in required_files if not (DATA_DIRECTORY / f"EQSANS_{run}.nxs.h5").is_file()]
    if missing_runs:
        pytest.skip(f"Required IPTS-37618 runs are not available: {missing_runs}")

    try:
        with amend_config(data_dir=str(DATA_DIRECTORY)):
            # Criterion 1: load_all_files completes with the three runs as one comma-separated string
            merged_counts, merged_charge = _load_blocked_beam(",".join(BLOCKED_BEAM_RUNS), tmp_path)
            single_runs = [_load_blocked_beam(run, tmp_path) for run in BLOCKED_BEAM_RUNS]

        single_counts = [counts for counts, _ in single_runs]
        single_charges = [charge for _, charge in single_runs]
        # Criterion 2: the merged workspace carries the sums of the single-run counts and proton charges
        # The runs have wavelength bands that differ by about 2e-5 A, and the loader transforms every run after the
        # first with the bands of the first one, so events near the band edges can move in or out of the range:
        # the counts agree to about 1e-5 (the sign depends on the order of the runs), not exactly.
        assert merged_counts == pytest.approx(sum(single_counts), rel=2e-5)
        assert merged_charge == pytest.approx(sum(single_charges), rel=1e-6)
        # Criterion 3: the merged rate per proton charge lies between the extreme single-run rates, within the
        # tolerance of criterion 2 because single-run rates can be closer to each other than the band-edge effect
        rates = [counts / charge for counts, charge in single_runs]
        merged_rate = merged_counts / merged_charge
        assert min(rates) * (1 - 2e-5) <= merged_rate <= max(rates) * (1 + 2e-5)
    finally:
        mtd.clear()
