from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from cohere_beamlines.aps_28idb import instrument as instrument_module
from cohere_beamlines.aps_28idb.diffractometers import create_diffractometer


def _make_instrument(detector=None, diffractometer=None, conf_params=None):
    """Create an instrument without relying on the base-class constructor."""
    instr = instrument_module.Instrument_aps_28idb.__new__(
        instrument_module.Instrument_aps_28idb
    )
    instr.det_obj = detector
    instr.diff_obj = diffractometer
    instr.conf_params = conf_params or {}
    instr.scan_ranges = None
    return instr


class _FakeSpecFile:
    """Minimal SPECFile stand-in supporting scan indexing."""

    def __init__(self, scan):
        self.scan = scan
        self.requested_index = None

    def __getitem__(self, index):
        self.requested_index = index
        return self.scan


def test_aps_28idb_convert_units_converts_detector_distance_to_meters():
    instr = _make_instrument()
    params = {"detdist": 250.0, "other": 12}

    result = instr.convert_units(params)

    assert result is params
    assert result == {"detdist": 0.25, "other": 12}


def test_aps_28idb_parse_metadata_returns_empty_without_specfile(monkeypatch):
    specfile_mock = Mock()
    monkeypatch.setattr(instrument_module.spec, "SPECFile", specfile_mock)

    instr = _make_instrument(conf_params={"config_instr": {}})

    assert instr.parse_metadata(1) == {}
    specfile_mock.assert_not_called()


def test_aps_28idb_parse_metadata_returns_empty_without_scan(monkeypatch):
    specfile_mock = Mock()
    monkeypatch.setattr(instrument_module.spec, "SPECFile", specfile_mock)

    instr = _make_instrument(
        conf_params={"config_instr": {"specfile": "sample.spec"}}
    )

    assert instr.parse_metadata(None) == {}
    specfile_mock.assert_not_called()


def test_aps_28idb_parse_metadata_uses_configured_specfile(monkeypatch):
    scan = SimpleNamespace(command="ascan eta 0 10 5")
    fake_specfile = _FakeSpecFile(scan)
    specfile_mock = Mock(return_value=fake_specfile)
    monkeypatch.setattr(instrument_module.spec, "SPECFile", specfile_mock)
    monkeypatch.setattr(
        instrument_module.spec,
        "getspec_scan",
        Mock(return_value=([0, 2, 4], None)),
    )

    instr = _make_instrument(
        diffractometer=create_diffractometer("huber"),
        conf_params={"config_instr": {"specfile": "configured.spec"}},
    )

    result = instr.parse_metadata(1)

    specfile_mock.assert_called_once_with("configured.spec")
    assert fake_specfile.requested_index == 0
    assert result["scanmot"] == "eta"
    assert result["scan_step"] == 2.0
    assert result["scanmot_posns"] == [0, 2, 4]


def test_aps_28idb_parse_metadata_keyword_specfile_overrides_config(
    monkeypatch,
):
    scan = SimpleNamespace(command="ascan eta 0 10 5")
    fake_specfile = _FakeSpecFile(scan)
    specfile_mock = Mock(return_value=fake_specfile)
    monkeypatch.setattr(instrument_module.spec, "SPECFile", specfile_mock)
    monkeypatch.setattr(
        instrument_module.spec,
        "getspec_scan",
        Mock(return_value=([1, 2, 3], None)),
    )

    instr = _make_instrument(
        diffractometer=create_diffractometer("huber"),
        conf_params={"config_instr": {"specfile": "configured.spec"}},
    )

    result = instr.parse_metadata(2, specfile="override.spec")

    specfile_mock.assert_called_once_with("override.spec")
    assert fake_specfile.requested_index == 1
    assert result["scanmot_posns"] == [1, 2, 3]


def test_aps_28idb_parse_metadata_reads_motor_positions_and_energy(
    monkeypatch,
):
    scan = SimpleNamespace(
        command="ascan eta 0 10 5",
        init_motor_pos={
            "INIT_MOPO_Mu": 1.0,
            "INIT_MOPO_Eta": 2.0,
            "INIT_MOPO_Chi": 3.0,
            "INIT_MOPO_Phi": 4.0,
            "INIT_MOPO_Nu": 5.0,
            "INIT_MOPO_Delta": 6.0,
            "INIT_MOPO_camdist": 1000.0,
            "INIT_MOPO_Energy": 12.0,
        },
    )
    fake_specfile = _FakeSpecFile(scan)
    monkeypatch.setattr(
        instrument_module.spec,
        "SPECFile",
        Mock(return_value=fake_specfile),
    )
    monkeypatch.setattr(
        instrument_module.spec,
        "getspec_scan",
        Mock(return_value=([0, 2, 4], None)),
    )

    instr = _make_instrument(
        diffractometer=create_diffractometer("huber"),
        conf_params={"config_instr": {"specfile": "sample.spec"}},
    )

    result = instr.parse_metadata(1)

    assert result["mu"] == 1.0
    assert result["eta"] == 2.0
    assert result["chi"] == 3.0
    assert result["phi"] == 4.0
    assert result["nu"] == 5.0
    assert result["del"] == 6.0
    assert result["detdist"] == 1000.0
    assert result["energy"] == 12.0
    assert result["scanmot_posns"] == [0, 2, 4]


def test_aps_28idb_parse_metadata_returns_empty_when_specfile_fails(
    monkeypatch, capsys
):
    monkeypatch.setattr(
        instrument_module.spec,
        "SPECFile",
        Mock(side_effect=OSError("cannot read file")),
    )
    instr = _make_instrument(
        conf_params={"config_instr": {"specfile": "broken.spec"}}
    )

    result = instr.parse_metadata(1)

    assert result == {}
    output = capsys.readouterr().out
    assert "cannot read file" in output
    assert "Could not parse broken.spec" in output


def test_aps_28idb_datainfo4scans_delegates_to_detector():
    detector = Mock()
    detector.files4scans.return_value = [[(1, "/data/scan1.h5")]]
    instr = _make_instrument(detector=detector)
    instr.scan_ranges = [[1, 2]]

    result = instr.datainfo4scans()

    detector.files4scans.assert_called_once_with([[1, 2]])
    assert result == [[(1, "/data/scan1.h5")]]


def test_aps_28idb_get_scan_array_delegates_to_detector():
    detector = Mock()
    expected = ("data", [0, 0])
    detector.get_scan_array.return_value = expected
    instr = _make_instrument(detector=detector)

    result = instr.get_scan_array("/data/scan1.h5")

    detector.get_scan_array.assert_called_once_with("/data/scan1.h5")
    assert result == expected


def test_aps_28idb_create_instr_builds_instrument_and_parses_scan_ranges(
    monkeypatch,
):
    detector = object()
    diffractometer = object()
    detector_params = {
        "detector": "s28eiger2-si",
        "diffractometer": "huber",
    }
    configs = {
        "config": {"scan": "1, 3-5, 7"},
        "config_instr": detector_params,
        "config_prep": {"min_frames": 10},
    }

    monkeypatch.setattr(
        instrument_module.diff,
        "create_diffractometer",
        Mock(return_value=diffractometer),
    )
    monkeypatch.setattr(
        instrument_module.det,
        "create_detector",
        Mock(return_value=detector),
    )

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, conf_params):
            self.det_obj = det_obj
            self.diff_obj = diff_obj
            self.conf_params = conf_params
            self.scan_ranges = None

    monkeypatch.setattr(
        instrument_module,
        "Instrument_aps_28idb",
        FakeInstrument,
    )

    instr = instrument_module.create_instr(configs)

    assert instr.det_obj is detector
    assert instr.diff_obj is diffractometer
    assert instr.scan_ranges == [[1, 1], [3, 5], [7, 7]]
    assert detector_params["min_frames"] == 10
    instrument_module.det.create_detector.assert_called_once_with(
        "s28eiger2-si",
        detector_params,
    )
    instrument_module.diff.create_diffractometer.assert_called_once_with(
        "huber"
    )


def test_aps_28idb_create_instr_sets_scan_ranges_to_none_when_unconfigured(
    monkeypatch,
):
    configs = {
        "config": {},
        "config_instr": {
            "detector": "s28eiger2-si",
            "diffractometer": "huber",
        },
    }

    monkeypatch.setattr(
        instrument_module.diff,
        "create_diffractometer",
        Mock(return_value=object()),
    )
    monkeypatch.setattr(
        instrument_module.det,
        "create_detector",
        Mock(return_value=object()),
    )

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, conf_params):
            self.scan_ranges = None

    monkeypatch.setattr(
        instrument_module,
        "Instrument_aps_28idb",
        FakeInstrument,
    )

    instr = instrument_module.create_instr(configs)

    assert instr.scan_ranges is None


def test_aps_28idb_create_instr_checks_detector_params_when_needed(
    monkeypatch,
):
    configs = {
        "config": {},
        "config_instr": {
            "detector": "s28eiger2-si",
            "diffractometer": "huber",
        },
    }
    detector = object()
    mandatory_params_mock = Mock()
    monkeypatch.setattr(
        instrument_module.det,
        "check_mandatory_params",
        mandatory_params_mock,
    )
    monkeypatch.setattr(
        instrument_module.det,
        "create_detector",
        Mock(return_value=detector),
    )
    monkeypatch.setattr(
        instrument_module.diff,
        "create_diffractometer",
        Mock(return_value=object()),
    )

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, conf_params):
            self.scan_ranges = None

    monkeypatch.setattr(
        instrument_module,
        "Instrument_aps_28idb",
        FakeInstrument,
    )

    instrument_module.create_instr(configs, need_det=True)

    mandatory_params_mock.assert_called_once_with(
        "s28eiger2-si",
        configs["config_instr"],
    )


def test_aps_28idb_create_instr_raises_when_detector_is_not_configured():
    configs = {
        "config": {},
        "config_instr": {"diffractometer": "huber"},
    }

    with pytest.raises(
        ValueError,
        match="detector name not configured",
    ):
        instrument_module.create_instr(configs)


def test_aps_28idb_create_instr_raises_when_diffractometer_is_not_configured():
    configs = {
        "config": {},
        "config_instr": {"detector": "s28eiger2-si"},
    }

    with pytest.raises(
        ValueError,
        match="diffractometer name not configured",
    ):
        instrument_module.create_instr(configs)