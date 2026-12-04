import h5py
import numpy as np
import pytest

from cohere_beamlines.esrf_id01 import detectors


def test_serf_id01_nodes4scans_includes_ranges_and_excludes_scans():
    detector = detectors.Detector_mpxgaas.__new__(
        detectors.Detector_mpxgaas
    )
    detector.exclude_scans = [2, 5]

    result = detector.nodes4scans([(1, 3), (4, 5)])

    assert result == [
        [
            (1, "1.1/measurement/mpxgaas"),
            (3, "3.1/measurement/mpxgaas"),
        ],
        [(4, "4.1/measurement/mpxgaas")],
    ]


def test_serf_id01_get_scan_array_reads_and_transposes_data(tmp_path):
    h5file = tmp_path / "scan.h5"
    source = np.arange(24).reshape(2, 3, 4)

    with h5py.File(h5file, "w") as h5f:
        h5f.create_dataset("scan/measurement/mpxgaas", data=source)

    detector = detectors.Detector_mpxgaas.__new__(
        detectors.Detector_mpxgaas
    )
    detector.h5file = str(h5file)
    detector.roi = None
    detector.max_crop = None

    result, offset = detector.get_scan_array(
        "scan/measurement/mpxgaas"
    )

    np.testing.assert_array_equal(result, source.T)
    assert offset == [0, 0]


def test_serf_id01_get_scan_array_applies_roi_and_max_crop(
    tmp_path, monkeypatch
):
    h5file = tmp_path / "scan.h5"
    source = np.arange(24).reshape(2, 3, 4)

    with h5py.File(h5file, "w") as h5f:
        h5f.create_dataset("scan/measurement/mpxgaas", data=source)

    detector = detectors.Detector_mpxgaas.__new__(
        detectors.Detector_mpxgaas
    )
    detector.h5file = str(h5file)
    detector.roi = [0, 1, 0, 1]
    detector.max_crop = [0, 1, 0, 1]

    roi_offset = [10, 20]
    crop_offset = [11, 21]

    def apply_roi(data):
        np.testing.assert_array_equal(data, source.T)
        return data + 1, roi_offset

    def apply_max_crop(data, offset):
        assert offset == roi_offset
        return data[1:], crop_offset

    monkeypatch.setattr(detector, "get_roi_slice", apply_roi)
    monkeypatch.setattr(detector, "get_max_crop_slice", apply_max_crop)

    result, offset = detector.get_scan_array(
        "scan/measurement/mpxgaas"
    )

    np.testing.assert_array_equal(result, (source.T + 1)[1:])
    assert offset == crop_offset


def test_serf_id01_create_detector_uses_registered_factory(monkeypatch):
    expected = object()
    params = {"h5file": "scan.h5"}

    def factory(received_params):
        assert received_params is params
        return expected

    monkeypatch.setattr(detectors, "dets", {"test-detector": factory})

    result = detectors.create_detector("test-detector", params)

    assert result is expected


def test_serf_id01_create_detector_raises_for_unknown_name():
    with pytest.raises(KeyError):
        detectors.create_detector("unknown-detector", {})