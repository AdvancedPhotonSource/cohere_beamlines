import numpy as np
import pytest

from cohere_beamlines.common.det import Detector


class _ConcreteDetector(Detector):
    """Concrete detector for testing the common Detector base class."""

    name = "TEST"
    #beam_zero = [12, 34]
    beam_zero = [5, 5]
    det_roi = (0, 10, 0, 10)

    def get_scan_array(self, scan_info):
        return scan_info


class _BandBackgroundDetector(_ConcreteDetector):
    """Test detector allowed to remove horizontal band background."""

    name = "BSE"
    rbb_smooth_sigma = 0.0


def test_aps_34idc_init_sets_default_parameters():
    detector = _ConcreteDetector({})

    assert detector.min_frames == 0
    assert detector.exclude_scans == []
    assert detector.roi is None
    assert detector.max_crop is None
    assert detector.beam_zero == [5,5]
    assert detector.darkfield is None
    assert detector.whitefield is None


def test_aps_34idc_init_sets_configured_parameters():
    params = {
        "min_frames": 3,
        "exclude_scans": [10, 12],
        "max_crop": [64, 80],
        "beam_zero": [20, 30],
    }

    detector = _ConcreteDetector(params)

    assert detector.min_frames == 3
    assert detector.exclude_scans == [10, 12]
    assert detector.max_crop == [64, 80]
    assert detector.beam_zero == [20, 30]


def test_aps_34idc_init_requires_roi_format_when_roi_is_set():
    with pytest.raises(ValueError, match="roi_format must be specified"):
        _ConcreteDetector({"roi": [1, 2, 3, 4]})


def test_aps_34idc_init_converts_center_point_distance_roi():
    detector = _ConcreteDetector(
        {
            "roi": [10, 20, 6, 8],
            "roi_format": "center_point_dist",
        }
    )

    assert detector.roi == [7, 6, 16, 8]


def test_aps_34idc_init_clamps_center_point_roi_start_at_zero():
    detector = _ConcreteDetector(
        {
            "roi": [2, 3, 6, 8],
            "roi_format": "center_point_dist",
        }
    )

    assert detector.roi == [0, 6, 0, 8]


def test_aps_34idc_init_converts_start_end_roi_to_start_distance():
    detector = _ConcreteDetector(
        {
            "roi": [2, 5, 12, 25],
            "roi_format": "start_point_end_point",
        }
    )

    assert detector.roi == [2, 10, 5, 20]


def test_aps_34idc_init_accepts_start_point_distance_roi():
    roi = [2, 10, 5, 20]
    detector = _ConcreteDetector(
        {
            "roi": roi,
            "roi_format": "start_point_dist",
        }
    )

    assert detector.roi == roi


def test_aps_34idc_init_rejects_unsupported_roi_format():
    with pytest.raises(ValueError, match="roi_format .* not supported"):
        _ConcreteDetector(
            {
                "roi": [1, 2, 3, 4],
                "roi_format": "unsupported",
            }
        )


def test_aps_34idc_get_roi_slice_crops_data_and_returns_offset():
    detector = _ConcreteDetector(
        {
            "roi": [1, 3, 2, 4],
            "roi_format": "start_point_dist",
        }
    )
    data = np.arange(6 * 7 * 2).reshape(6, 7, 2)

    cropped, offset = detector.get_roi_slice(data)

    np.testing.assert_array_equal(cropped, data[1:4, 2:6, :])
    assert offset == [1, 2]


def test_aps_34idc_get_roi_slice_limits_crop_to_data_shape():
    detector = _ConcreteDetector(
        {
            "roi": [4, 10, 5, 10],
            "roi_format": "start_point_dist",
        }
    )
    data = np.ones((6, 7, 2))

    cropped, offset = detector.get_roi_slice(data)

    assert cropped.shape == (2, 2, 2)
    assert offset == [4, 5]


def test_aps_34idc_get_roi_slice_crops_darkfield_and_whitefield():
    detector = _ConcreteDetector(
        {
            "roi": [1, 2, 2, 3],
            "roi_format": "start_point_dist",
        }
    )
    detector.darkfield = np.arange(5 * 6).reshape(5, 6)
    detector.whitefield = np.arange(5 * 6).reshape(5, 6) + 100
    data = np.ones((5, 6, 2))

    detector.get_roi_slice(data)

    np.testing.assert_array_equal(
        detector.darkfield, np.arange(5 * 6).reshape(5, 6)[1:3, 2:5]
    )
    np.testing.assert_array_equal(
        detector.whitefield,
        (np.arange(5 * 6).reshape(5, 6) + 100)[1:3, 2:5],
    )


def test_aps_34idc_get_max_crop_slice_crops_around_peak_and_updates_offset():
    detector = _ConcreteDetector({})
    detector.max_crop = [4, 6]

    data = np.ones((10, 12, 5))
    data[5, 6, 3] = 100.0

    cropped, offset = detector.get_max_crop_slice(data, [1, 2])
    assert cropped.shape == (4, 6, 5)
    assert offset == [4, 5]


def test_aps_34idc_get_max_crop_slice_zeros_bad_peak_before_selecting_next():
    detector = _ConcreteDetector({})
    detector.max_crop = [4, 4]

    data = np.ones((9, 9, 2))
    data[4, 4, :] = 100  # Its four neighbours are nonzero here, so it is valid.
    data[2, 2, :] = 200
    data[1, 2, :] = 0
    data[3, 2, :] = 0  # Both vertical neighbours are zero: bad pixel.

    cropped, offset = detector.get_max_crop_slice(data, [0, 0])

    # The bad maximum is cleared across both frames; the next maximum is used.
    np.testing.assert_array_equal(data[2, 2, :], [0, 0])
    assert offset == [2, 2]
    assert cropped.shape == (4, 4, 2)
    assert np.all(cropped[2, 2, :] == 100)


def test_aps_34idc_get_beamzero_returns_configured_beam_center():
    detector = _ConcreteDetector({"beam_zero": [21, 45]})

    assert detector.get_beamzero() == [21, 45]


def test_aps_34idc_get_realpixelpos_returns_input_pixel():
    detector = _ConcreteDetector({})
    pixel = [15, 27]

    assert detector.get_realpixelpos(pixel) == pixel


def test_aps_34idc_get_det_roi_returns_detector_roi():
    detector = _ConcreteDetector({})

    assert detector.get_det_roi() == (0, 10, 0, 10)


def test_aps_34idc_remove_horizontal_band_background_rejects_other_detector():
    detector = _ConcreteDetector({})
    stack = np.zeros((4, 3, 2))

    with pytest.raises(ValueError, match="does not apply to detector"):
        detector.remove_horizontal_band_background(stack, smooth_sigma=0)


def test_aps_34idc_remove_horizontal_band_background_rejects_non_3d_stack():
    detector = _BandBackgroundDetector({})
    stack = np.zeros((4, 3))

    with pytest.raises(ValueError, match=r"stack must be \(Y, X, T\)"):
        detector.remove_horizontal_band_background(stack, smooth_sigma=0)


def test_aps_34idc_remove_horizontal_band_background_uses_median_when_robust():
    detector = _BandBackgroundDetector({})
    stack = np.zeros((4, 2, 1), dtype=np.float64)
    stack[:, 0, 0] = [0, 0, 0, 100]

    corrected = detector.remove_horizontal_band_background(
        stack, smooth_sigma=0, robust=True
    )

    assert corrected.dtype == np.float32
    # The median across axis 0 for the first column is zero.
    np.testing.assert_allclose(corrected[:, 0, 0], [0, 0, 0, 100])


def test_aps_34idc_remove_horizontal_band_background_uses_mean_when_not_robust():
    detector = _BandBackgroundDetector({})
    stack = np.zeros((4, 2, 1), dtype=np.float32)
    stack[:, 0, 0] = [0, 0, 0, 100]

    corrected = detector.remove_horizontal_band_background(
        stack, smooth_sigma=0, robust=False
    )

    np.testing.assert_allclose(corrected[:, 0, 0], [-25, -25, -25, 75])


def test_aps_34idc_remove_horizontal_band_background_smoothing_returns_finite_data():
    detector = _BandBackgroundDetector({})
    rng = np.random.default_rng(1234)
    stack = rng.normal(size=(8, 5, 3)).astype(np.float32)

    corrected = detector.remove_horizontal_band_background(
        stack, smooth_sigma=1.0
    )

    assert corrected.shape == stack.shape
    assert corrected.dtype == np.float32
    assert np.all(np.isfinite(corrected))

# One note: the remove_horizontal_band_background implementation reduces along axis 0, then broadcasts the estimated background along that same axis. The background tests above reflect that implementation. If the intended behavior is to estimate one background value per image row, that method may need a separate review of its axis choice and comments.