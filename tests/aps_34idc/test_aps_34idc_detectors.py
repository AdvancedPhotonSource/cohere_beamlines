import numpy as np
import pytest

from cohere_beamlines.aps_34idc import detectors


def _tim2_without_init(det_roi=(0, 4, 0, 4)):
    """Create a TIM2 instance without depending on Detector.__init__."""
    detector = detectors.Detector_34idcTIM2.__new__(
        detectors.Detector_34idcTIM2
    )
    detector.det_roi = det_roi
    detector.seamsize = (4, 5)
    detector.whitefield = None
    detector.darkfield = None
    detector.Imult = None
    detector.beam_zero = [256, 256]
    return detector


def test_aps_34idc_tim1_correct_frame_without_darkfield(monkeypatch):
    detector = detectors.Detector_34idcTIM1.__new__(
        detectors.Detector_34idcTIM1
    )
    detector.det_roi = (0, 2, 0, 2)

    frame = np.arange(4).reshape(2, 2)
    monkeypatch.setattr(detectors.ut, "read_tif", lambda _: frame)

    result = detector.correct_frame("frame.tif")

    np.testing.assert_array_equal(result, frame)


def test_aps_34idc_tim1_correct_frame_masks_darkfield_pixels(monkeypatch):
    detector = detectors.Detector_34idcTIM1.__new__(
        detectors.Detector_34idcTIM1
    )
    detector.det_roi = (1, 2, 1, 2)
    detector.darkfield = np.zeros((4, 4))
    detector.darkfield[1, 1] = 2

    frame = np.full((2, 2), 10.0)
    monkeypatch.setattr(detectors.ut, "read_tif", lambda _: frame)

    result = detector.correct_frame("frame.tif")

    expected = np.array([[0.0, 10.0], [10.0, 10.0]])
    np.testing.assert_array_equal(result, expected)


def test_aps_34idc_tim1_get_det_roi_returns_first_four_values():
    detector = detectors.Detector_34idcTIM1.__new__(
        detectors.Detector_34idcTIM1
    )
    detector.det_roi = (2, 10, 3, 12, "extra")

    assert detector.get_det_roi() == (2, 10, 3, 12)


def test_aps_34idc_tim1_check_mandatory_params_requires_data_dir():
    with pytest.raises(ValueError, match="data_dir parameter not configured"):
        detectors.Detector_34idcTIM1.check_mandatory_params({})


def test_aps_34idc_tim1_check_mandatory_params_rejects_missing_directory(
    tmp_path,
):
    missing_dir = tmp_path / "missing"

    with pytest.raises(ValueError, match="does not exist"):
        detectors.Detector_34idcTIM1.check_mandatory_params(
            {"data_dir": str(missing_dir)}
        )


def test_aps_34idc_tim1_check_mandatory_params_accepts_existing_directory(
    tmp_path,
):
    detectors.Detector_34idcTIM1.check_mandatory_params(
        {"data_dir": str(tmp_path)}
    )


def test_aps_34idc_tim2_correct_frame_applies_whitefield_and_darkfield(
    monkeypatch,
):
    detector = _tim2_without_init()
    detector.whitefield = np.full((4, 4), 2.0)
    detector.darkfield = np.zeros((4, 4))
    detector.darkfield[0, 1] = 2
    detector.Imult = 10.0

    frame = np.full((4, 4), 4.0)
    monkeypatch.setattr(detectors.ut, "read_tif", lambda _: frame)

    result = detector.correct_frame("frame.tif")

    expected = np.full((4, 4), 20.0)
    expected[0, 1] = 0.0
    np.testing.assert_array_equal(result, expected)


def test_aps_34idc_tim2_correct_frame_replaces_nonfinite_values(
    monkeypatch,
):
    detector = _tim2_without_init()
    detector.whitefield = np.ones((4, 4))
    detector.darkfield = None
    detector.Imult = 1.0

    frame = np.ones((4, 4))
    frame[0, 0] = np.nan
    frame[0, 1] = np.inf
    monkeypatch.setattr(detectors.ut, "read_tif", lambda _: frame)

    result = detector.correct_frame("frame.tif")

    assert result[0, 0] == 0
    assert result[0, 1] == 0
    assert np.all(np.isfinite(result))


def test_aps_34idc_tim2_insert_seam_adds_rows_and_columns():
    detector = _tim2_without_init(det_roi=(250, 12, 250, 12))
    frame = np.ones((12, 12))

    result, seam_added = detector.insert_seam(frame)

    assert seam_added is True
    assert result.shape == (16, 17)
    np.testing.assert_array_equal(result[6:10, :], 0)
    np.testing.assert_array_equal(result[:, 6:11], 0)


def test_aps_34idc_tim2_insert_seam_does_not_change_roi_before_seam():
    detector = _tim2_without_init(det_roi=(10, 20, 10, 20))
    frame = np.ones((20, 20))

    result, seam_added = detector.insert_seam(frame)

    assert seam_added is False
    assert result.shape == frame.shape
    np.testing.assert_array_equal(result, frame)


def test_aps_34idc_tim2_get_det_roi_adjusts_crossing_roi():
    detector = _tim2_without_init(det_roi=(250, 12, 250, 12))

    assert detector.get_det_roi() == [250, 16, 250, 17]


def test_aps_34idc_tim2_get_det_roi_adjusts_roi_starting_at_seam():
    detector = _tim2_without_init(det_roi=(256, 10, 256, 10))

    assert detector.get_det_roi() == [260, 10, 261, 10]


def test_aps_34idc_tim2_get_beamzero_accounts_for_seams():
    detector = _tim2_without_init()
    detector.beam_zero = [256, 255]

    assert detector.get_beamzero() == [260, 255]


def test_aps_34idc_tim2_get_realpixelpos_accounts_for_roi_and_seam():
    detector = _tim2_without_init(det_roi=(10, 512, 20, 512))

    assert detector.get_realpixelpos([256, 10]) == [270, 30]


def test_aps_34idc_tim2_check_mandatory_params_requires_data_dir():
    with pytest.raises(ValueError, match="data_dir parameter not configured"):
        detectors.Detector_34idcTIM2.check_mandatory_params({})


def test_aps_34idc_tim2_check_mandatory_params_requires_whitefield(
    tmp_path,
):
    with pytest.raises(
        ValueError, match="whitefield_filename parameter not configured"
    ):
        detectors.Detector_34idcTIM2.check_mandatory_params(
            {"data_dir": str(tmp_path)}
        )


def test_aps_34idc_tim2_check_mandatory_params_requires_darkfield(
    tmp_path,
):
    whitefield = tmp_path / "whitefield.tif"
    whitefield.touch()

    with pytest.raises(
        ValueError, match="darkfield_filename parameter not configured"
    ):
        detectors.Detector_34idcTIM2.check_mandatory_params(
            {
                "data_dir": str(tmp_path),
                "whitefield_filename": str(whitefield),
            }
        )


def test_aps_34idc_tim2_check_mandatory_params_accepts_valid_paths(
    tmp_path,
):
    whitefield = tmp_path / "whitefield.tif"
    darkfield = tmp_path / "darkfield.tif"
    whitefield.touch()
    darkfield.touch()

    detectors.Detector_34idcTIM2.check_mandatory_params(
        {
            "data_dir": str(tmp_path),
            "whitefield_filename": str(whitefield),
            "darkfield_filename": str(darkfield),
        }
    )


def test_aps_34idc_dirs4scans_filters_by_range_frames_and_exclusions(
    tmp_path,
):
    detector = detectors.Detector_34idcTIM1.__new__(
        detectors.Detector_34idcTIM1
    )
    detector.data_dir = str(tmp_path)
    detector.min_frames = 2
    detector.exclude_scans = [3]

    # Scan 1 has enough files; scan 2 does not; scan 3 is excluded;
    # scan 5 has enough files.
    for scan, file_count in ((1, 2), (2, 1), (3, 2), (5, 2)):
        scan_dir = tmp_path / f"data_S{scan}"
        scan_dir.mkdir()
        for index in range(file_count):
            (scan_dir / f"file_{index}.dat").touch()

    result = detector.dirs4scans([[1, 3], [5, 5]])

    assert len(result) == 2
    assert [scan for scan, _ in result[0]] == [1]
    assert [scan for scan, _ in result[1]] == [5]
    assert all(path.endswith(f"data_S{scan}") for group in result for scan, path in group)


def test_aps_34idc_get_scan_array_sorts_tif_slices_and_returns_offset(
    tmp_path,
):
    detector = detectors.Detector_34idcTIM1.__new__(
        detectors.Detector_34idcTIM1
    )
    detector.roi = None
    detector.max_crop = None

    # File order is deliberately different from numeric slice order.
    (tmp_path / "slice_10.tif").touch()
    (tmp_path / "slice_2.tif").touch()
    (tmp_path / "not_a_slice.txt").touch()

    frames = {
        "slice_2.tif": np.full((2, 2), 2),
        "slice_10.tif": np.full((2, 2), 10),
    }
    detector.correct_frame = lambda path: frames[path.split("/")[-1]]

    result, offset = detector.get_scan_array(str(tmp_path))

    assert result.shape == (2, 2, 2)
    np.testing.assert_array_equal(result[:, :, 0], frames["slice_2.tif"])
    np.testing.assert_array_equal(result[:, :, 1], frames["slice_10.tif"])
    assert offset == [0, 0]


def test_aps_34idc_create_detector_returns_requested_detector():
    # The constructors may initialize additional base-class settings, so this
    # test checks the factory's detector selection using a patched class.
    class FakeDetector:
        def __init__(self, params):
            self.params = params

    original = detectors.dets["34idcTIM1"]
    detectors.dets["34idcTIM1"] = FakeDetector
    try:
        params = {"data_dir": "/some/path"}
        result = detectors.create_detector("34idcTIM1", params)
    finally:
        detectors.dets["34idcTIM1"] = original

    assert isinstance(result, FakeDetector)
    assert result.params == params