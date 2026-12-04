import numpy as np
import pytest

from cohere_beamlines.aps_7idd import detectors


def _bare_detector():
    """Create a detector without relying on the base-class initializer."""
    detector = object.__new__(detectors.Detector_7iddrobot)
    detector.data_dir = None
    detector.min_frames = 1
    detector.exclude_scans = []
    detector.roi = None
    detector.max_crop = None
    detector.darkfield = None
    return detector


def test_aps_7idd_dirs4scans_returns_scans_in_requested_ranges(tmp_path):
    detector = _bare_detector()
    detector.data_dir = str(tmp_path)
    detector.min_frames = 2
    detector.exclude_scans = [3]

    # Each directory needs at least min_frames entries to be included.
    for scan in (2, 3, 4, 7, 8):
        scan_dir = tmp_path / f"data_S{scan}"
        scan_dir.mkdir()
        (scan_dir / "frame_001.tif").touch()
        (scan_dir / "frame_002.tif").touch()

    # This directory has too few entries and should be ignored.
    short_dir = tmp_path / "data_S5"
    short_dir.mkdir()
    (short_dir / "frame_001.tif").touch()

    result = detector.dirs4scans([[2, 4], [7, 8]])

    assert result == [
        [
            (2, str(tmp_path / "data_S2")),
            (4, str(tmp_path / "data_S4")),
        ],
        [
            (7, str(tmp_path / "data_S7")),
            (8, str(tmp_path / "data_S8")),
        ],
    ]


def test_aps_7idd_get_scan_array_reads_frames_in_numeric_order(
    tmp_path, monkeypatch
):
    detector = _bare_detector()
    scan_dir = tmp_path / "data_S12"
    scan_dir.mkdir()

    for name in ("frame_10.tif", "frame_2.tif", "not_a_frame.txt"):
        (scan_dir / name).touch()

    frames = {
        "frame_2.tif": np.full((2, 3), 2),
        "frame_10.tif": np.full((2, 3), 10),
    }
    monkeypatch.setattr(
        detectors.ut,
        "read_tif",
        lambda path: frames[path.split("/")[-1]],
    )

    data, offset = detector.get_scan_array(str(scan_dir))

    expected = np.stack([frames["frame_2.tif"], frames["frame_10.tif"]], axis=-1)
    np.testing.assert_array_equal(data, expected)
    assert offset == [0, 0]


def test_aps_7idd_correct_without_darkfield_returns_input():
    detector = _bare_detector()
    data = np.arange(12).reshape(2, 2, 3)

    result = detector.correct(data)

    np.testing.assert_array_equal(result, data)


def test_aps_7idd_correct_multiplies_by_2d_darkfield():
    detector = _bare_detector()
    detector.darkfield = np.array([[2, 3], [4, 5]])
    data = np.ones((2, 2, 3))

    result = detector.correct(data)

    expected = np.array([[2, 3], [4, 5]])[:, :, np.newaxis] * data
    np.testing.assert_array_equal(result, expected)


def test_aps_7idd_correct_multiplies_by_3d_darkfield():
    detector = _bare_detector()
    detector.darkfield = np.full((2, 2, 3), 2)
    data = np.ones((2, 2, 3))

    result = detector.correct(data)

    np.testing.assert_array_equal(result, np.full((2, 2, 3), 2))


def test_aps_7idd_init_sets_data_dir_and_reads_darkfield(tmp_path, monkeypatch):
    darkfield_path = tmp_path / "darkfield.tif"
    darkfield_path.touch()
    darkfield = np.ones((2, 2))
    monkeypatch.setattr(detectors.ut, "read_tif", lambda path: darkfield)

    detector = detectors.Detector_7iddrobot(
        {
            "data_dir": str(tmp_path),
            "darkfield_filename": str(darkfield_path),
        }
    )

    assert detector.data_dir == str(tmp_path)
    np.testing.assert_array_equal(detector.darkfield, darkfield)


def test_aps_7idd_check_mandatory_params_requires_data_dir():
    with pytest.raises(ValueError, match="data_dir parameter not configured"):
        detectors.Detector_7iddrobot.check_mandatory_params({})


def test_aps_7idd_check_mandatory_params_requires_existing_directory(
    tmp_path,
):
    missing_dir = tmp_path / "does_not_exist"

    with pytest.raises(ValueError, match="does not exist"):
        detectors.Detector_7iddrobot.check_mandatory_params(
            {"data_dir": str(missing_dir)}
        )


def test_aps_7idd_check_mandatory_params_accepts_existing_directory(tmp_path):
    assert (
        detectors.Detector_7iddrobot.check_mandatory_params(
            {"data_dir": str(tmp_path)}
        )
        is None
    )


def test_aps_7idd_create_detector_selects_detector_class(monkeypatch):
    class DummyDetector:
        def __init__(self, params):
            self.params = params

    monkeypatch.setitem(detectors.dets, "dummy", DummyDetector)
    params = {"example": "value"}

    result = detectors.create_detector("dummy", params)

    assert isinstance(result, DummyDetector)
    assert result.params == params


def test_aps_7idd_check_mandatory_params_dispatches_to_detector(monkeypatch):
    calls = []

    class DummyDetector:
        @staticmethod
        def check_mandatory_params(params):
            calls.append(params)
            return "checked"

    monkeypatch.setitem(detectors.dets, "dummy", DummyDetector)
    params = {"example": "value"}

    result = detectors.check_mandatory_params("dummy", params)

    assert result == "checked"
    assert calls == [params]