import os

import numpy as np
import pytest

from cohere_beamlines.aps_1ide import detectors


def test_aps_1ide_asi_correct_frame_without_whitefield(monkeypatch):
    detector = detectors.ASI.__new__(detectors.ASI)
    detector.whitefield = None

    raw_frame = np.array([[1.0, np.nan], [np.inf, 4.0]])
    monkeypatch.setattr(detectors.ut, "read_tif", lambda _: raw_frame)

    result = detector.correct_frame("frame.tif")

    np.testing.assert_array_equal(result, [[1.0, 0.0], [0.0, 4.0]])


def test_aps_1ide_asi_correct_frame_with_whitefield(monkeypatch):
    detector = detectors.ASI.__new__(detectors.ASI)
    detector.whitefield = np.array([[2.0, 4.0]])
    detector.Imult = 10.0

    monkeypatch.setattr(
        detectors.ut, "read_tif", lambda _: np.array([[6.0, 8.0]])
    )

    result = detector.correct_frame("frame.tif")

    np.testing.assert_allclose(result, [[30.0, 20.0]])


def test_aps_1ide_bse_correct_frame_without_darkfield(monkeypatch):
    detector = detectors.BSE.__new__(detectors.BSE)
    detector.darkfield = None

    monkeypatch.setattr(
        detectors.ut, "read_tif", lambda _: np.array([[5.5, 2.0]])
    )

    result = detector.correct_frame("frame.tif")

    np.testing.assert_array_equal(result, [[5, 2]])
    assert result.dtype == np.int32


def test_aps_1ide_bse_correct_frame_with_darkfield(monkeypatch):
    detector = detectors.BSE.__new__(detectors.BSE)
    detector.darkfield = np.array([[10, 8]], dtype=np.int32)

    monkeypatch.setattr(
        detectors.ut, "read_tif", lambda _: np.array([[3, 5]])
    )

    result = detector.correct_frame("frame.tif")

    np.testing.assert_array_equal(result, [[7, 3]])


def test_aps_1ide_get_scan_array_orders_frames_by_number(tmp_path):
    scan_dir = tmp_path / "data_S1234"
    scan_dir.mkdir()

    # Create filenames in an order different from their numeric suffixes.
    for filename in ("frame_10.tif", "frame_2.tif", "not_a_frame.txt"):
        (scan_dir / filename).touch()

    detector = detectors.ASI.__new__(detectors.ASI)
    detector.roi = None
    detector.max_crop = None

    frames = {
        "frame_2.tif": np.full((2, 2), 2),
        "frame_10.tif": np.full((2, 2), 10),
    }
    detector.correct_frame = lambda filename: frames[os.path.basename(filename)]

    data, offset = detector.get_scan_array(str(scan_dir))

    expected = np.stack(
        [np.full((2, 2), 2), np.full((2, 2), 10)],
        axis=-1,
    )
    np.testing.assert_array_equal(data, expected)
    assert offset == [0, 0]


def test_aps_1ide_dirs4scans_filters_directories_and_scans(tmp_path):
    data_dir = tmp_path / "data"
    data_dir.mkdir()

    # Each accepted scan directory needs at least two entries.
    for scan in (1001, 1002, 1004, 1006, 1007):
        scan_dir = data_dir / f"data_S{scan:04d}"
        scan_dir.mkdir()
        (scan_dir / "frame_1.tif").touch()
        (scan_dir / "frame_2.tif").touch()

    # Too few entries, an excluded scan, and a directory with an invalid suffix.
    (data_dir / "data_S1003").mkdir()
    excluded_dir = data_dir / "data_S1005"
    excluded_dir.mkdir()
    (excluded_dir / "frame_1.tif").touch()
    (excluded_dir / "frame_2.tif").touch()
    (data_dir / "not_a_scan").mkdir()

    detector = detectors.ASI.__new__(detectors.ASI)
    detector.data_dir = str(data_dir)
    detector.min_frames = 2
    detector.exclude_scans = [1005]

    result = detector.dirs4scans([[1001, 1004], [1006, 1007]])

    expected = [
        [
            (1001, str(data_dir / "data_S1001")),
            (1002, str(data_dir / "data_S1002")),
            (1004, str(data_dir / "data_S1004")),
        ],
        [
            (1006, str(data_dir / "data_S1006")),
            (1007, str(data_dir / "data_S1007")),
        ],
    ]
    assert result == expected


@pytest.mark.parametrize("detector_class", [detectors.ASI, detectors.BSE])
def test_aps_1ide_check_mandatory_params_requires_data_dir(detector_class):
    with pytest.raises(ValueError, match="data_dir parameter not configured"):
        detector_class.check_mandatory_params({})


@pytest.mark.parametrize("detector_class", [detectors.ASI, detectors.BSE])
def test_aps_1ide_check_mandatory_params_requires_existing_directory(
    detector_class, tmp_path
):
    missing_dir = tmp_path / "missing"

    with pytest.raises(ValueError, match="does not exist"):
        detector_class.check_mandatory_params({"data_dir": str(missing_dir)})


@pytest.mark.parametrize("detector_class", [detectors.ASI, detectors.BSE])
def test_aps_1ide_check_mandatory_params_accepts_existing_directory(
    detector_class, tmp_path
):
    data_dir = tmp_path / "data"
    data_dir.mkdir()

    assert detector_class.check_mandatory_params({"data_dir": str(data_dir)}) is None