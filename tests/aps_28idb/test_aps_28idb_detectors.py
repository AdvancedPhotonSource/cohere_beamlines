import h5py
import numpy as np
import pytest

from cohere_beamlines.aps_28idb.detectors import (
    Detector_s28eiger2_si,
    check_mandatory_params,
    create_detector,
)


def _make_detector(data_dir, **params):
    """Create a detector and explicitly set attributes used by these tests."""
    detector = Detector_s28eiger2_si({"data_dir": str(data_dir), **params})

    # Set these explicitly so the tests don't depend on Detector defaults.
    detector.data_dir = str(data_dir)
    detector.exclude_scans = params.get("exclude_scans", [])
    detector.min_frames = params.get("min_frames", 0)
    detector.roi = params.get("roi")
    detector.max_crop = params.get("max_crop")
    detector.darkfield = params.get("darkfield")
    detector.whitefield = params.get("whitefield")

    return detector


def _write_scan(path, scan_number, frames):
    """Write a minimal HDF5 file in the naming format parsed by files4scans."""
    filename = path / f"data_S{scan_number:04d}_00000.h5"
    with h5py.File(filename, "w") as h5f:
        h5f.create_dataset(
            "entry/data/data",
            data=np.ones((frames, 2, 3), dtype=np.float32),
        )
    return filename


def test_aps_28idb_correct_returns_data_when_no_fields_are_configured(tmp_path):
    detector = _make_detector(tmp_path)
    data = np.array([[[1.0, np.nan], [np.inf, 4.0]]])

    result = detector.correct(data)

    np.testing.assert_array_equal(
        result,
        np.nan_to_num(data),
    )


def test_aps_28idb_correct_applies_darkfield_and_whitefield(tmp_path):
    detector = _make_detector(
        tmp_path,
        darkfield=np.array([[2.0, 4.0], [6.0, 8.0]]),
        whitefield=np.array([[2.0, 2.0], [3.0, 4.0]]),
    )
    detector.Imult = 3.0
    data = np.ones((2, 2, 1), dtype=np.float32)

    result = detector.correct(data)

    expected = np.array(
        [
            [[3.0], [6.0]],
            [[6.0], [6.0]],
        ],
        dtype=np.float32,
    )
    np.testing.assert_allclose(result, expected)


def test_aps_28idb_get_det_roi_returns_first_four_values(tmp_path):
    detector = _make_detector(tmp_path)
    detector.det_roi = [1, 20, 3, 40, "extra"]

    assert detector.get_det_roi() == [1, 20, 3, 40]


def test_aps_28idb_files4scans_filters_excluded_and_short_scans(tmp_path):
    scan_1 = _write_scan(tmp_path, 1, frames=3)
    _write_scan(tmp_path, 2, frames=3)  # Excluded by configuration.
    _write_scan(tmp_path, 3, frames=1)  # Too few frames.
    scan_5 = _write_scan(tmp_path, 5, frames=3)

    # Files that should be ignored.
    (tmp_path / "not_a_scan.txt").write_text("ignore")
    (tmp_path / "invalid_name_00000.h5").write_text("ignore")

    detector = _make_detector(
        tmp_path,
        exclude_scans=[2],
        min_frames=2,
    )

    result = detector.files4scans([[1, 3], [5, 6]])

    assert result == [
        [(1, str(scan_1))],
        [(5, str(scan_5))],
    ]


def test_aps_28idb_files4scans_returns_empty_list_when_no_scans_match(tmp_path):
    detector = _make_detector(tmp_path)

    assert detector.files4scans([[10, 12]]) == []


def test_aps_28idb_get_scan_array_transposes_data_and_returns_zero_offset(tmp_path):
    detector = _make_detector(tmp_path)
    source_data = np.arange(12, dtype=np.float32).reshape(2, 2, 3)
    filename = tmp_path / "scan.h5"

    with h5py.File(filename, "w") as h5f:
        h5f.create_dataset("entry/data/data", data=source_data)

    result, offset = detector.get_scan_array(str(filename))

    np.testing.assert_array_equal(result, source_data.T)
    assert offset == [0, 0]


def test_aps_28idb_check_mandatory_params_raises_when_data_dir_is_missing():
    with pytest.raises(
        ValueError,
        match="data_dir parameter not configured",
    ):
        Detector_s28eiger2_si.check_mandatory_params({})


def test_aps_28idb_check_mandatory_params_raises_for_missing_directory(tmp_path):
    missing_dir = tmp_path / "does_not_exist"

    with pytest.raises(ValueError, match="does not exist"):
        Detector_s28eiger2_si.check_mandatory_params(
            {"data_dir": str(missing_dir)}
        )


def test_aps_28idb_check_mandatory_params_accepts_existing_directory(tmp_path):
    assert Detector_s28eiger2_si.check_mandatory_params(
        {"data_dir": str(tmp_path)}
    ) is None


def test_aps_28idb_create_detector_returns_requested_detector(tmp_path):
    detector = create_detector(
        "s28eiger2-si",
        {"data_dir": str(tmp_path)},
    )

    assert isinstance(detector, Detector_s28eiger2_si)


def test_aps_28idb_check_mandatory_params_dispatches_to_detector(tmp_path):
    assert check_mandatory_params(
        "s28eiger2-si",
        {"data_dir": str(tmp_path)},
    ) is None


def test_aps_28idb_create_detector_raises_for_unknown_name(tmp_path):
    with pytest.raises(KeyError):
        create_detector("unknown-detector", {"data_dir": str(tmp_path)})