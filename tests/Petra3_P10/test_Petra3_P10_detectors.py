# tests/test_petra3_p10_detectors.py

import h5py
import numpy as np
import pytest

import cohere_beamlines.Petra3_P10.detectors as detectors


def test_Petra3_P10_detector_registry_contains_supported_detectors():
    assert detectors.dets["e4m"] is detectors.Detector_e4m
    assert detectors.dets["e2500"] is detectors.Detector_e2500


def test_Petra3_P10_create_detector_uses_registered_class(monkeypatch):
    class FakeDetector:
        def __init__(self, params):
            self.params = params

    monkeypatch.setitem(detectors.dets, "fake", FakeDetector)
    params = {"setting": "test"}

    result = detectors.create_detector("fake", params)

    assert isinstance(result, FakeDetector)
    assert result.params is params


def test_Petra3_P10_check_mandatory_params_e4m_accepts_valid_params(tmp_path):
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    darkfield_file = tmp_path / "darkfield.npy"
    np.save(darkfield_file, np.ones((2, 2)))

    result = detectors.Detector_e4m.check_mandatory_params(
        {
            "data_dir": str(data_dir),
            "sample": "sample",
            "darkfield_filename": str(darkfield_file),
            "detector_module": 0,
        }
    )

    assert result is None


@pytest.mark.parametrize(
    ("params", "message"),
    [
        ({}, "data_dir parameter not configured"),
        ({"data_dir": "/path/that/does/not/exist"}, "does not exist"),
    ],
)
def test_Petra3_P10_check_mandatory_params_e4m_rejects_invalid_data_dir(
    params, message
):
    with pytest.raises(ValueError, match=message):
        detectors.Detector_e4m.check_mandatory_params(params)


def test_Petra3_P10_check_mandatory_params_e4m_rejects_missing_sample(
    tmp_path,
):
    data_dir = tmp_path / "data"
    data_dir.mkdir()

    with pytest.raises(ValueError, match="sample parameter not configured"):
        detectors.Detector_e4m.check_mandatory_params({"data_dir": str(data_dir)})


def test_Petra3_P10_check_mandatory_params_e4m_rejects_missing_darkfield(
    tmp_path,
):
    data_dir = tmp_path / "data"
    data_dir.mkdir()

    with pytest.raises(ValueError, match="darkfield_filename parameter not configured"):
        detectors.Detector_e4m.check_mandatory_params(
            {"data_dir": str(data_dir), "sample": "sample"}
        )


def test_Petra3_P10_check_mandatory_params_e4m_rejects_missing_detector_module(
    tmp_path,
):
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    darkfield_file = tmp_path / "darkfield.npy"
    np.save(darkfield_file, np.ones((2, 2)))

    with pytest.raises(ValueError, match="detector_module parameter not configured"):
        detectors.Detector_e4m.check_mandatory_params(
            {
                "data_dir": str(data_dir),
                "sample": "sample",
                "darkfield_filename": str(darkfield_file),
            }
        )


def test_Petra3_P10_check_mandatory_params_e2500_accepts_valid_params(tmp_path):
    data_dir = tmp_path / "data"
    data_dir.mkdir()

    result = detectors.Detector_e2500.check_mandatory_params(
        {"data_dir": str(data_dir), "sample": "sample"}
    )

    assert result is None


def test_Petra3_P10_check_mandatory_params_e2500_rejects_missing_data_dir():
    with pytest.raises(ValueError, match="data_dir parameter not configured"):
        detectors.Detector_e2500.check_mandatory_params({})


def test_Petra3_P10_check_mandatory_params_e2500_rejects_missing_sample(tmp_path):
    data_dir = tmp_path / "data"
    data_dir.mkdir()

    with pytest.raises(ValueError, match="sample parameter not configured"):
        detectors.Detector_e2500.check_mandatory_params({"data_dir": str(data_dir)})


def test_Petra3_P10_e4m_correct_applies_darkfield_mask():
    detector = object.__new__(detectors.Detector_e4m)
    detector.darkfield = np.array([[1, 0], [0.5, 1]])

    data = np.ones((2, 2, 3))
    result = detector.correct(data)

    expected = np.array(
        [
            [[1, 1, 1], [0, 0, 0]],
            [[0.5, 0.5, 0.5], [1, 1, 1]],
        ]
    )
    np.testing.assert_array_equal(result, expected)


def test_Petra3_P10_e2500_correct_applies_darkfield_mask():
    detector = object.__new__(detectors.Detector_e2500)
    detector.darkfield = np.array([[1, 0], [0, 1]])

    data = np.full((2, 2, 2), 4.0)
    result = detector.correct(data)

    expected = np.array(
        [
            [[4, 4], [0, 0]],
            [[0, 0], [4, 4]],
        ]
    )
    np.testing.assert_array_equal(result, expected)


def test_Petra3_P10_dirs4scans_includes_existing_scans_and_skips_excluded(
    tmp_path, capsys
):
    detector = object.__new__(detectors.Detector_e2500)
    detector.data_dir = str(tmp_path)
    detector.sample = "sample"
    detector.exclude_scans = [2]
    detector.min_frames = None

    for scan in (1, 3):
        (tmp_path / f"sample_{scan:05d}").mkdir()

    result = detector.dirs4scans([[1, 3], [5, 5]])

    assert result == [
        [
            (1, str(tmp_path / "sample_00001")),
            (3, str(tmp_path / "sample_00003")),
        ]
    ]
    assert "sample_00002" not in capsys.readouterr().out


def test_Petra3_P10_dirs4scans_skips_missing_directories(tmp_path, capsys):
    detector = object.__new__(detectors.Detector_e2500)
    detector.data_dir = str(tmp_path)
    detector.sample = "sample"
    detector.exclude_scans = []
    detector.min_frames = None

    (tmp_path / "sample_00002").mkdir()

    result = detector.dirs4scans([[1, 2]])

    assert result == [[(2, str(tmp_path / "sample_00002"))]]
    assert "scan directory" in capsys.readouterr().out


def test_Petra3_P10_dirs4scans_filters_scans_below_min_frames(
    tmp_path, monkeypatch, capsys
):
    detector = object.__new__(detectors.Detector_e2500)
    detector.data_dir = str(tmp_path)
    detector.sample = "sample"
    detector.exclude_scans = []
    detector.min_frames = 5

    for scan in (1, 2):
        (tmp_path / f"sample_{scan:05d}").mkdir()

    class FakeP10Scan:
        def __init__(self, data_dir, sample, scan, pathsave, creat_save_folder):
            self.scan = scan

        def get_command_infor(self):
            return {"motor1_step_num": "3" if self.scan == 1 else "5"}

    monkeypatch.setattr(detectors.p10sr, "P10Scan", FakeP10Scan)

    result = detector.dirs4scans([[1, 2]])

    assert result == [[(2, str(tmp_path / "sample_00002"))]]
    assert "fewer than 5 files" in capsys.readouterr().out


def test_Petra3_P10_get_scan_array_reads_corrects_and_returns_data(tmp_path):
    detector = object.__new__(detectors.Detector_e2500)
    detector.name = "e2500"
    detector.slice = np.s_[:, :, :]
    detector.darkfield = np.ones((4, 3))
    detector.roi = None
    detector.max_crop = None

    scan_dir = tmp_path / "scan"
    detector_dir = scan_dir / detector.name
    detector_dir.mkdir(parents=True)

    raw_data = np.arange(24).reshape(2, 3, 4)
    with h5py.File(detector_dir / "scan_data_0001.h5", "w") as h5_file:
        h5_file.create_dataset("entry/data/data", data=raw_data)

    result, offset = detector.get_scan_array(str(scan_dir))

    np.testing.assert_array_equal(result, raw_data.astype(float).T)
    assert offset == [0, 0]


def test_Petra3_P10_get_scan_array_applies_roi_then_max_crop(tmp_path):
    detector = object.__new__(detectors.Detector_e2500)
    detector.name = "e2500"
    detector.slice = np.s_[:, :, :]
    detector.darkfield = np.ones((4, 3))
    detector.roi = (1, 2)
    detector.max_crop = (3, 4)

    scan_dir = tmp_path / "scan"
    detector_dir = scan_dir / detector.name
    detector_dir.mkdir(parents=True)

    raw_data = np.arange(24).reshape(2, 3, 4)
    with h5py.File(detector_dir / "scan_data_0001.h5", "w") as h5_file:
        h5_file.create_dataset("entry/data/data", data=raw_data)

    calls = []

    def fake_roi(data):
        calls.append("roi")
        return data + 1, [1, 2]

    def fake_max_crop(data, offset):
        calls.append(("max_crop", offset.copy()))
        return data + 1, [3, 4]

    detector.get_roi_slice = fake_roi
    detector.get_max_crop_slice = fake_max_crop

    result, offset = detector.get_scan_array(str(scan_dir))

    assert calls == ["roi", ("max_crop", [1, 2])]
    np.testing.assert_array_equal(result, raw_data.astype(float).T + 2)
    assert offset == [3, 4]