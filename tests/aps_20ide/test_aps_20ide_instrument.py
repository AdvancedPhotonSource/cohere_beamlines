import h5py
import numpy as np
import pytest

from cohere_beamlines.aps_20ide import instrument


def _make_instrument(det_obj=None, diff_obj=None, conf_params=None):
    """Create an instrument without invoking the base-class constructor."""
    obj = object.__new__(instrument.Instrument_aps_20ide)
    obj.det_obj = det_obj
    obj.diff_obj = diff_obj
    obj.conf_params = conf_params or {}
    obj.scan_ranges = None
    return obj


def test_aps_20ide_convert_units_converts_detector_axes_from_mm_to_m():
    diff_obj = type(
        "FakeDiffractometer",
        (),
        {"detectoraxes_mne": ("DetZ", "DetX", "DetY")},
    )()
    instr = _make_instrument(diff_obj=diff_obj)
    params = {"DetZ": 1000, "DetX": -250, "DetY": 50}

    result = instr.convert_units(params)

    assert result is params
    assert result == {"DetZ": 1.0, "DetX": -0.25, "DetY": 0.05}


def test_aps_20ide_parse_metadata_returns_empty_dict_without_data_dir():
    instr = _make_instrument(conf_params={"config_instr": {}})

    assert instr.parse_metadata(123) == {}


def test_aps_20ide_parse_metadata_reads_scan_values(tmp_path):
    scan_file = tmp_path / "sample_123.detector.h5"
    with h5py.File(scan_file, "w") as h5f:
        h5f.create_dataset("SMS/E/HR/samRy", data=[1.0, 3.0, 5.0])
        h5f.create_dataset("DMS/DetZ", data=[10.0])
        h5f.create_dataset("DMS/DetX", data=[20.0])
        h5f.create_dataset("DMS/DetY", data=[30.0])
        h5f.create_dataset("HEM/Energy", data=[12.5])

    diff_obj = type(
        "FakeDiffractometer",
        (),
        {
            "sampleaxes_mne": ("samRy",),
            "detectoraxes_mne": ("DetZ", "DetX", "DetY"),
            "detectordist_mne": "detdist",
        },
    )()
    instr = _make_instrument(diff_obj=diff_obj)

    result = instr.parse_metadata(123, data_dir=str(tmp_path))

    assert result["scanmot"] == "samRy"
    np.testing.assert_array_equal(result["scanmot_posns"], [1.0, 3.0, 5.0])
    assert result["DetZ"] == 10.0
    assert result["DetX"] == 20.0
    assert result["DetY"] == 30.0
    assert result["detdist"] == 0
    assert result["energy"] == 12.5

    # The expected step is the difference between adjacent positions.
    # This assertion also checks the scan-step calculation in parse_metadata.
    assert result["scan_step"] == pytest.approx(2.0)


def test_aps_20ide_parse_metadata_uses_configured_data_dir(tmp_path):
    scan_file = tmp_path / "scan_5.h5"
    with h5py.File(scan_file, "w") as h5f:
        h5f.create_dataset("SMS/E/HR/samRy", data=[0.0, 2.0])

    diff_obj = type(
        "FakeDiffractometer",
        (),
        {
            "sampleaxes_mne": ("samRy",),
            "detectoraxes_mne": (),
            "detectordist_mne": "detdist",
        },
    )()
    instr = _make_instrument(
        diff_obj=diff_obj,
        conf_params={"config_instr": {"data_dir": str(tmp_path)}},
    )

    result = instr.parse_metadata(5)

    assert result["scanmot"] == "samRy"
    np.testing.assert_array_equal(result["scanmot_posns"], [0.0, 2.0])


def test_aps_20ide_datainfo4scans_delegates_to_detector():
    expected = [[(10, "/data/scan_10.h5")]]
    detector = type(
        "FakeDetector",
        (),
        {"files4scans": lambda self, ranges: expected if ranges == [[10, 10]] else None},
    )()
    instr = _make_instrument(det_obj=detector)
    instr.scan_ranges = [[10, 10]]

    assert instr.datainfo4scans() == expected


def test_aps_20ide_get_scan_array_delegates_to_detector():
    expected = (np.ones((2, 2)), [0, 0])
    detector = type(
        "FakeDetector",
        (),
        {"get_scan_array": lambda self, scan_dir: expected},
    )()
    instr = _make_instrument(det_obj=detector)

    assert instr.get_scan_array("/data/scan_10.h5") == expected


def test_aps_20ide_create_instr_requires_detector_name():
    configs = {"config": {}, "config_instr": {}}

    with pytest.raises(ValueError, match="detector name not configured"):
        instrument.create_instr(configs)


def test_aps_20ide_create_instr_parses_scan_ranges_and_merges_prep_params(
    monkeypatch,
):
    detector_obj = object()
    captured = {}

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, conf_params):
            captured["det_obj"] = det_obj
            captured["diff_obj"] = diff_obj
            captured["conf_params"] = conf_params

    monkeypatch.setattr(instrument, "Instrument_aps_20ide", FakeInstrument)
    monkeypatch.setattr(instrument, "Diffractometer", lambda: "fake-diffractometer")
    monkeypatch.setattr(
        instrument.det,
        "create_detector",
        lambda name, params: captured.update(
            detector_name=name, detector_params=params
        ) or detector_obj,
    )

    configs = {
        "config": {"scan": "10,12-15,20"},
        "config_instr": {"detector": "ASI", "data_dir": "/data"},
        "config_prep": {"roi": [1, 2, 3, 4]},
    }

    result = instrument.create_instr(configs)

    assert isinstance(result, FakeInstrument)
    assert result.scan_ranges == [[10, 10], [12, 15], [20, 20]]
    assert captured["detector_name"] == "ASI"
    assert captured["detector_params"]["roi"] == [1, 2, 3, 4]
    assert captured["detector_params"]["data_dir"] == "/data"
    assert captured["det_obj"] is detector_obj
    assert captured["diff_obj"] == "fake-diffractometer"


def test_aps_20ide_create_instr_checks_detector_params_when_needed(monkeypatch):
    calls = []
    detector_obj = object()

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, conf_params):
            pass

    monkeypatch.setattr(instrument, "Instrument_aps_20ide", FakeInstrument)
    monkeypatch.setattr(instrument, "Diffractometer", lambda: object())
    monkeypatch.setattr(
        instrument.det,
        "check_mandatory_params",
        lambda name, params: calls.append((name, params)),
    )
    monkeypatch.setattr(
        instrument.det,
        "create_detector",
        lambda name, params: detector_obj,
    )

    configs = {
        "config": {},
        "config_instr": {"detector": "ASI"},
    }

    instrument.create_instr(configs, need_det=True)

    assert len(calls) == 1
    assert calls[0][0] == "ASI"


def test_aps_20ide_create_instr_does_not_check_params_unless_needed(monkeypatch):
    calls = []
    detector_obj = object()

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, conf_params):
            pass

    monkeypatch.setattr(instrument, "Instrument_aps_20ide", FakeInstrument)
    monkeypatch.setattr(instrument, "Diffractometer", lambda: object())
    monkeypatch.setattr(
        instrument.det,
        "check_mandatory_params",
        lambda name, params: calls.append(name),
    )
    monkeypatch.setattr(
        instrument.det,
        "create_detector",
        lambda name, params: detector_obj,
    )

    instrument.create_instr(
        {"config": {}, "config_instr": {"detector": "ASI"}},
        need_det=False,
    )

    assert calls == []


