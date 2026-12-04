from types import SimpleNamespace

import pytest

from cohere_beamlines.aps_7idd import instrument


def _bare_instrument():
    """Create an Instrument_aps_7idd instance without calling its initializer."""
    return object.__new__(instrument.Instrument_aps_7idd)


def test_aps_7idd_parse_detector_reads_detector_and_roi(monkeypatch):
    class FakeScan:
        def getheader_element(self, key):
            if key == "UIMDET":
                return "pilatus:"
            if key == "UIMR5":
                return "1 100 2 200"
            raise KeyError(key)

    monkeypatch.setattr(
        instrument.spec,
        "SPECFile",
        lambda specfile: [FakeScan()],
    )

    result = instrument.parse_detector("experiment.spec", 1)

    assert result == {
        "detector": "pilatus",
        "roi": [1, 100, 2, 200],
    }


def test_aps_7idd_parse_detector_returns_empty_dict_if_scan_cannot_be_loaded(
    monkeypatch, capsys
):
    def raise_error(_specfile):
        raise OSError("SPEC file unavailable")

    monkeypatch.setattr(instrument.spec, "SPECFile", raise_error)

    result = instrument.parse_detector("missing.spec", 1)

    assert result == {}
    output = capsys.readouterr().out
    assert "SPEC file unavailable" in output
    assert "Could not parse missing.spec" in output


def test_aps_7idd_convert_units_converts_detector_distance_to_meters():
    instr = _bare_instrument()
    instr.diff_obj = instrument.Diffractometer()
    params = {"radius": 250.0, "other": 12}

    result = instr.convert_units(params)

    assert result is params
    assert result["radius"] == pytest.approx(0.25)
    assert result["other"] == 12

def test_aps_7idd_parse_metadata_returns_empty_dict_without_specfile():
    instr = _bare_instrument()
    instr.conf_params = {"config_instr": {}}

    assert instr.parse_metadata(1) == {}
    assert instr.parse_metadata(None, specfile="experiment.spec") == {}


def test_aps_7idd_parse_metadata_parses_scan_values_and_roi(monkeypatch):
    class FakeScan:
        command = "ascan th 0 10 5"
        init_motor_pos = {
            "INIT_MOPO_wedge": 1.0,
            "INIT_MOPO_Chi": 2.0,
            "INIT_MOPO_ThetaN": 3.0,
            "INIT_MOPO_Phi": 4.0,
            "INIT_MOPO_Yaw": 5.0,
            "INIT_MOPO_Pitch": 6.0,
            "INIT_MOPO_Radius": 250.0,
            "INIT_MOPO_Energy": 12.0,
        }

        def getheader_element(self, key):
            if key == "UIMDET":
                return "pilatus:"
            if key == "UIMR5":
                return ["1 100 2 200"]
            raise KeyError(key)

    fake_scan = FakeScan()
    fake_spec_file = [fake_scan]

    monkeypatch.setattr(
        instrument.spec,
        "SPECFile",
        lambda specfile: fake_spec_file,
    )
    monkeypatch.setattr(
        instrument.spec,
        "getspec_scan",
        lambda specfile, scan, motor: ([0, 2, 4], None),
    )

    instr = _bare_instrument()
    instr.conf_params = {"config_instr": {"specfile": "experiment.spec"}}
    instr.diff_obj = instrument.Diffractometer()

    result = instr.parse_metadata(1)

    assert result["scanmot"] == "th"
    assert result["scan_step"] == pytest.approx(2.0)
    assert result["wedge"] == pytest.approx(1.0)
    assert result["chi"] == pytest.approx(2.0)
    assert result["th"] == pytest.approx(3.0)
    assert result["phi"] == pytest.approx(4.0)
    assert result["yaw"] == pytest.approx(5.0)
    assert result["pitch"] == pytest.approx(6.0)
    assert result["radius"] == pytest.approx(250.0)
    assert result["energy"] == pytest.approx(12.0)
    assert result["detector"] == "pilatus"
    assert result["scanmot_posns"] == [0, 2, 4]
    assert result["roi"] == [1, 100, 2, 200]

def test_aps_7idd_parse_metadata_returns_none_if_specfile_cannot_be_loaded(
    monkeypatch, capsys
):
    def raise_error(_specfile):
        raise OSError("SPEC file unavailable")

    monkeypatch.setattr(instrument.spec, "SPECFile", raise_error)

    instr = _bare_instrument()
    instr.conf_params = {"config_instr": {}}

    result = instr.parse_metadata(1, specfile="missing.spec")

    assert result is None
    output = capsys.readouterr().out
    assert "SPEC file unavailable" in output
    assert "Could not parse missing.spec" in output


def test_aps_7idd_datainfo4scans_delegates_to_detector():
    instr = _bare_instrument()
    expected = [[(1, "/data/scan1")]]
    instr.scan_ranges = [[1, 1]]
    instr.det_obj = SimpleNamespace(
        dirs4scans=lambda ranges: expected if ranges == instr.scan_ranges else None
    )

    assert instr.datainfo4scans() == expected


def test_aps_7idd_get_scan_array_delegates_to_detector():
    instr = _bare_instrument()
    expected = ("data", [0, 0])
    instr.det_obj = SimpleNamespace(
        get_scan_array=lambda scan_dir: expected if scan_dir == "/data/scan1" else None
    )

    assert instr.get_scan_array("/data/scan1") == expected


def test_aps_7idd_create_instr_builds_instrument_and_parses_scan_ranges(
    monkeypatch,
):
    created = {}

    class FakeDiffractometer:
        pass

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, configs):
            self.det_obj = det_obj
            self.diff_obj = diff_obj
            self.configs = configs

    fake_detector = object()
    configs = {
        "config": {"scan": "1, 3-5"},
        "config_instr": {"detector": "test_detector"},
    }

    monkeypatch.setattr(instrument, "Diffractometer", FakeDiffractometer)
    monkeypatch.setattr(instrument, "Instrument_aps_7idd", FakeInstrument)
    monkeypatch.setattr(
        instrument.det,
        "create_detector",
        lambda detector, params: fake_detector,
    )

    result = instrument.create_instr(configs)

    assert isinstance(result, FakeInstrument)
    assert result.det_obj is fake_detector
    assert isinstance(result.diff_obj, FakeDiffractometer)
    assert result.scan_ranges == [[1, 1], [3, 5]]


def test_aps_7idd_create_instr_uses_config_mp_scan_and_prep_params(
    monkeypatch,
):
    created = {}

    class FakeDiffractometer:
        pass

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, configs):
            self.det_obj = det_obj
            self.diff_obj = diff_obj
            self.configs = configs

    fake_detector = object()
    configs = {
        "config": {"scan": "1"},
        "config_mp": {"scan": "8-9"},
        "config_instr": {"detector": "test_detector", "setting": "original"},
        "config_prep": {"setting": "prepared"},
    }

    def create_detector(detector_name, params):
        created["detector_name"] = detector_name
        created["params"] = params.copy()
        return fake_detector

    monkeypatch.setattr(instrument, "Diffractometer", FakeDiffractometer)
    monkeypatch.setattr(instrument, "Instrument_aps_7idd", FakeInstrument)
    monkeypatch.setattr(instrument.det, "create_detector", create_detector)

    result = instrument.create_instr(configs)

    assert result.scan_ranges == [[8, 9]]
    assert created["detector_name"] == "test_detector"
    assert created["params"]["setting"] == "prepared"


def test_aps_7idd_create_instr_checks_detector_params_when_needed(monkeypatch):
    calls = []

    class FakeDiffractometer:
        pass

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, configs):
            self.det_obj = det_obj

    fake_detector = object()
    configs = {
        "config": {},
        "config_instr": {"detector": "test_detector"},
    }

    monkeypatch.setattr(instrument, "Diffractometer", FakeDiffractometer)
    monkeypatch.setattr(instrument, "Instrument_aps_7idd", FakeInstrument)
    monkeypatch.setattr(
        instrument.det,
        "check_mandatory_params",
        lambda detector, params: calls.append((detector, params.copy())),
    )
    monkeypatch.setattr(
        instrument.det,
        "create_detector",
        lambda detector, params: fake_detector,
    )

    result = instrument.create_instr(configs, need_det=True)

    assert result.det_obj is fake_detector
    assert len(calls) == 1
    assert calls[0][0] == "test_detector"
    assert calls[0][1]["detector"] == "test_detector"


def test_aps_7idd_create_instr_raises_if_detector_is_not_configured(monkeypatch):
    class FakeDiffractometer:
        pass

    monkeypatch.setattr(instrument, "Diffractometer", FakeDiffractometer)

    with pytest.raises(
        ValueError,
        match="detector name not configured and could not be parsed",
    ):
        instrument.create_instr(
            {
                "config": {},
                "config_instr": {},
            }
        )


def test_aps_7idd_create_instr_raises_if_detector_creation_fails(monkeypatch):
    class FakeDiffractometer:
        pass

    monkeypatch.setattr(instrument, "Diffractometer", FakeDiffractometer)
    monkeypatch.setattr(
        instrument.det,
        "create_detector",
        lambda detector, params: None,
    )

    with pytest.raises(ValueError, match="failed create test_detector detector"):
        instrument.create_instr(
            {
                "config": {},
                "config_instr": {"detector": "test_detector"},
            }
        )