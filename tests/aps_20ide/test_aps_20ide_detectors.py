import h5py
import numpy as np
import pytest

from cohere_beamlines.aps_20ide import detectors


def _make_detector(detector_class, **attributes):
    """Create a detector without running its base-class constructor."""
    detector = object.__new__(detector_class)
    for name, value in attributes.items():
        setattr(detector, name, value)
    return detector


def _write_scan(path, data, **extra_datasets):
    """Write a minimal scan HDF5 file."""
    with h5py.File(path, "w") as h5f:
        exchange = h5f.create_group("exchange")
        exchange.create_dataset("data", data=data)
        for name, value in extra_datasets.items():
            exchange.create_dataset(name, data=value)


def test_aps_20ide_files4scans_filters_and_groups_scans(tmp_path):
    for scan in (10, 11, 12, 13, 14):
        _write_scan(tmp_path / f"scan_{scan}.h5", np.ones((2, 2, 2)))

    # These files should be ignored.
    (tmp_path / "not_a_scan.h5").write_text("not an HDF5 file")
    (tmp_path / "scan_12.txt").write_text("not a scan HDF5 file")

    detector = _make_detector(
        detectors.ASI,
        data_dir=str(tmp_path),
        exclude_scans=[11],
        min_frames=0,
    )

    result = detector.files4scans([[10, 12], [13, 14]])

    assert [[scan for scan, _ in group] for group in result] == [
        [10, 12],
        [13, 14],
    ]
    assert all(path.endswith(f"scan_{scan}.h5")
               for group in result for scan, path in group)


def test_aps_20ide_files4scans_filters_scans_with_too_few_frames(tmp_path):
    _write_scan(tmp_path / "scan_20.h5", np.ones((2, 3, 4)))
    _write_scan(tmp_path / "scan_21.h5", np.ones((4, 3, 4)))

    detector = _make_detector(
        detectors.ASI,
        data_dir=str(tmp_path),
        exclude_scans=[],
        min_frames=3,
    )

    result = detector.files4scans([[20, 21]])

    assert [scan for scan, _ in result[0]] == [21]


def test_aps_20ide_get_scan_array_transposes_data_and_returns_zero_offset(tmp_path):
    raw_data = np.arange(24).reshape(2, 3, 4)
    scan_path = tmp_path / "scan_30.h5"
    _write_scan(scan_path, raw_data)

    detector = _make_detector(
        detectors.ASI,
        whitefield=None,
        darkfield=None,
        Imult=None,
        roi=None,
        max_crop=None,
    )

    data, offset = detector.get_scan_array(str(scan_path))

    np.testing.assert_array_equal(data, raw_data.T)
    assert offset == [0, 0]


def test_aps_20ide_get_scan_array_loads_whitefield_from_hdf5(tmp_path):
    raw_data = np.full((2, 2, 3), 6.0)
    whitefield = np.full((2, 2, 3), 2.0)
    scan_path = tmp_path / "scan_31.h5"
    _write_scan(scan_path, raw_data, data_white=whitefield)

    detector = _make_detector(
        detectors.ASI,
        whitefield=None,
        darkfield=None,
        Imult=None,
        roi=None,
        max_crop=None,
    )

    data, _ = detector.get_scan_array(str(scan_path))

    assert detector.whitefield is not None
    assert detector.Imult == pytest.approx(2.0)
    np.testing.assert_allclose(data, np.full((3, 2, 2), 6.0))


@pytest.mark.parametrize("detector_class", [detectors.ASI, detectors.Lambda])
def test_aps_20ide_asi_and_lambda_correct_apply_darkfield_and_whitefield(
    detector_class,
):
    data = np.full((2, 2, 3), 12.0)
    darkfield = np.array([[1.0, 0.0], [1.0, 1.0]])
    whitefield = np.full((2, 2), 2.0)

    detector = _make_detector(
        detector_class,
        darkfield=darkfield,
        whitefield=whitefield,
        Imult=4.0,
    )

    corrected = detector.correct(data)

    expected = data * darkfield[:, :, np.newaxis]
    expected = expected / whitefield[:, :, np.newaxis] * 4.0
    np.testing.assert_allclose(corrected, expected)


def test_aps_20ide_asi_correct_converts_nonfinite_values_to_zero():
    detector = _make_detector(
        detectors.ASI,
        darkfield=None,
        whitefield=np.zeros((2, 2)),
        Imult=1.0,
    )

    corrected = detector.correct(np.ones((2, 2, 1)))

    assert np.all(np.isfinite(corrected))


def test_aps_20ide_asi_get_det_roi():
    detector = _make_detector(detectors.ASI)

    assert detector.get_det_roi() == detectors.ASI.det_roi


def test_aps_20ide_bse_correct_applies_darkfield_and_background_removal():
    data = np.array([[[5.0], [3.0]], [[7.0], [1.0]]])
    darkfield = np.full((2, 2), 2.0)
    detector = _make_detector(
        detectors.BSE,
        darkfield=darkfield,
        whitefield=None,
        Imult=None,
        rbb_smooth_sigma=50,
        rbb_robust=True,
    )

    detector.remove_horizontal_band_background = lambda frame, sigma, robust: frame

    corrected = detector.correct(data)

    np.testing.assert_array_equal(corrected, np.abs(darkfield[:, :, None] - data))


@pytest.mark.parametrize(
    "detector_class",
    [detectors.ASI, detectors.Lambda, detectors.BSE],
)
def test_aps_20ide_check_mandatory_params_requires_data_dir(detector_class):
    with pytest.raises(ValueError, match="data_dir parameter not configured"):
        detector_class.check_mandatory_params({})


@pytest.mark.parametrize(
    "detector_class",
    [detectors.ASI, detectors.Lambda, detectors.BSE],
)
def test_aps_20ide_check_mandatory_params_rejects_missing_directory(
    detector_class, tmp_path
):
    missing_dir = tmp_path / "does-not-exist"

    with pytest.raises(ValueError, match="does not exist"):
        detector_class.check_mandatory_params({"data_dir": str(missing_dir)})


@pytest.mark.parametrize(
    "detector_class",
    [detectors.ASI, detectors.Lambda, detectors.BSE],
)
def test_aps_20ide_check_mandatory_params_accepts_existing_directory(
    detector_class, tmp_path
):
    assert detector_class.check_mandatory_params({"data_dir": str(tmp_path)}) is None


def test_aps_20ide_create_detector_uses_detector_registry(monkeypatch):
    class FakeDetector:
        def __init__(self, params):
            self.params = params

    monkeypatch.setitem(detectors.dets, "Fake", FakeDetector)

    result = detectors.create_detector("Fake", {"value": 7})

    assert isinstance(result, FakeDetector)
    assert result.params == {"value": 7}


def test_aps_20ide_check_mandatory_params_uses_detector_registry(monkeypatch):
    class FakeDetector:
        @staticmethod
        def check_mandatory_params(params):
            return params["value"]

    monkeypatch.setitem(detectors.dets, "Fake", FakeDetector)

    assert detectors.check_mandatory_params("Fake", {"value": "checked"}) == "checked"