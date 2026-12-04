from types import SimpleNamespace

import pytest

from cohere_beamlines.aps_34idc import instrument


def _make_instrument():
    """Build an instrument instance without invoking the base constructor."""
    obj = instrument.Instrument_aps_34idc.__new__(
        instrument.Instrument_aps_34idc
    )
    obj.conf_params = {"config_instr": {}}
    obj.diff_obj = SimpleNamespace(
        sampleaxes_mne=("th", "chi", "phi"),
        sampleaxes_name=("Theta", "Chi", "Phi"),
        detectoraxes_mne=("delta", "gamma"),
        detectoraxes_name=("Delta", "Gamma"),
        detectordist_name="camdist",
        detectordist_mne="detdist",
    )
    return obj


class _FakeSpecScan:
    def __init__(
        self,
        command="ascan th 0 10 5 1",
        motor_positions=None,
        headers=None,
    ):
        self.command = command
        self.init_motor_pos = motor_positions or {}
        self.headers = headers or {}

    def getheader_element(self, name):
        if name not in self.headers:
            raise KeyError(name)
        return self.headers[name]


class _FakeSpecFile:
    def __init__(self, scans):
        self.scans = scans

    def __getitem__(self, index):
        return self.scans[index]


def test_aps_34idc_parse_detector_parses_detector_and_roi(monkeypatch):
    scan = _FakeSpecScan(
        headers={
            "UIMDET": "34idcTIM2:",
            "UIMR5": "1 256 4 512",
        }
    )
    monkeypatch.setattr(
        instrument.spec, "SPECFile", lambda _: _FakeSpecFile([scan])
    )

    result = instrument.parse_detector("experiment.spec", 1)

    assert result == {
        "detector": "34idcTIM2",
        "det_roi": [1, 256, 4, 512],
    }


def test_aps_34idc_parse_detector_returns_empty_dict_when_scan_is_unavailable(
    monkeypatch, capsys
):
    def raise_error(_):
        raise IndexError("scan not found")

    monkeypatch.setattr(instrument.spec, "SPECFile", raise_error)

    result = instrument.parse_detector("missing.spec", 1)

    assert result == {}
    output = capsys.readouterr().out
    assert "scan not found" in output
    assert "Could not parse missing.spec" in output


def test_aps_34idc_parse_detector_keeps_detector_when_roi_is_invalid(
    monkeypatch, capsys
):
    scan = _FakeSpecScan(
        headers={
            "UIMDET": "34idcTIM1:",
            "UIMR5": "not valid roi",
        }
    )
    monkeypatch.setattr(
        instrument.spec, "SPECFile", lambda _: _FakeSpecFile([scan])
    )

    result = instrument.parse_detector("experiment.spec", 1)

    assert result == {"detector": "34idcTIM1"}
    assert capsys.readouterr().out


def test_aps_34idc_parse_metadata_returns_empty_dict_without_specfile():
    obj = _make_instrument()

    assert obj.parse_metadata(1) == {}


def test_aps_34idc_parse_metadata_returns_empty_dict_without_scan():
    obj = _make_instrument()
    obj.conf_params = {
        "config_instr": {"specfile": "experiment.spec"}
    }

    assert obj.parse_metadata(None) == {}


def test_aps_34idc_parse_metadata_reads_scan_and_motor_metadata(monkeypatch):
    motor_positions = {
        "INIT_MOPO_Theta": 1.1,
        "INIT_MOPO_Chi": 2.2,
        "INIT_MOPO_Phi": 3.3,
        "INIT_MOPO_Delta": 4.4,
        "INIT_MOPO_Gamma": 5.5,
        "INIT_MOPO_camdist": 600.0,
        "INIT_MOPO_Energy": 12.4,
    }
    scan = _FakeSpecScan(
        command="ascan th 0 10 5 1",
        motor_positions=motor_positions,
        headers={
            "UIMDET": "34idcTIM2:",
            "UIMR5": "1 256 4 512 999",
        },
    )
    specfile = _FakeSpecFile([scan])
    monkeypatch.setattr(instrument.spec, "SPECFile", lambda _: specfile)
    monkeypatch.setattr(
        instrument.spec,
        "getspec_scan",
        lambda sf, scan_number, motor_name: ([0, 2, 4], None),
    )

    obj = _make_instrument()
    obj.conf_params = {
        "config_instr": {"specfile": "experiment.spec"}
    }

    result = obj.parse_metadata(1)

    assert result["scanmot"] == "th"
    assert result["scan_step"] == 2.0
    assert result["th"] == 1.1
    assert result["chi"] == 2.2
    assert result["phi"] == 3.3
    assert result["delta"] == 4.4
    assert result["gamma"] == 5.5
    assert result["detdist"] == 600.0
    assert result["energy"] == 12.4
    assert result["scanmot_posns"] == [0, 2, 4]
    assert result["detector"] == "34idcTIM2"
    # parse_metadata truncates the ROI to its first four values.
    assert result["det_roi"] == [1, 256, 4, 512]


def test_aps_34idc_parse_metadata_uses_specfile_keyword_argument(monkeypatch):
    scan = _FakeSpecScan(
        headers={
            "UIMDET": "34idcTIM1",
            "UIMR5": "0 256 0 256",
        }
    )
    monkeypatch.setattr(
        instrument.spec, "SPECFile", lambda _: _FakeSpecFile([scan])
    )
    monkeypatch.setattr(
        instrument.spec,
        "getspec_scan",
        lambda *args: ([], None),
    )

    obj = _make_instrument()

    result = obj.parse_metadata(1, specfile="from-kwargs.spec")

    assert result["detector"] == "34idcTIM1"
    assert result["det_roi"] == [0, 256, 0, 256]


def test_aps_34idc_parse_metadata_handles_unavailable_spec_scan(
    monkeypatch, capsys
):
    def raise_error(_):
        raise IndexError("scan not found")

    monkeypatch.setattr(instrument.spec, "SPECFile", raise_error)

    obj = _make_instrument()
    result = obj.parse_metadata(1, specfile="missing.spec")

    assert result == {}
    output = capsys.readouterr().out
    assert "scan not found" in output
    assert "Could not parse missing.spec" in output


def test_aps_34idc_convert_units_converts_detector_distance_to_meters():
    obj = _make_instrument()
    params = {"detdist": 750.0, "other": 12}

    result = obj.convert_units(params)

    assert result is params
    assert result["detdist"] == pytest.approx(0.75)
    assert result["other"] == 12


def test_aps_34idc_datainfo4scans_delegates_to_detector():
    obj = _make_instrument()
    obj.scan_ranges = [[1, 3], [5, 5]]
    obj.det_obj = SimpleNamespace(
        dirs4scans=lambda ranges: ["scan directories", ranges]
    )

    assert obj.datainfo4scans() == [
        "scan directories",
        [[1, 3], [5, 5]],
    ]


def test_aps_34idc_create_instr_parses_ranges_and_merges_parameters(
    monkeypatch,
):
    created = {}

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, conf_params):
            self.det_obj = det_obj
            self.diff_obj = diff_obj
            self.conf_params = conf_params

    def fake_create_detector(name, params):
        created["detector_name"] = name
        created["detector_params"] = params
        return "fake detector"

    monkeypatch.setattr(instrument, "Diffractometer", lambda: "fake diff")
    monkeypatch.setattr(instrument.det, "create_detector", fake_create_detector)
    monkeypatch.setattr(instrument, "Instrument_aps_34idc", FakeInstrument)
    monkeypatch.setattr(
        instrument,
        "parse_detector",
        lambda specfile, scan: {
            "detector": "34idcTIM2",
            "det_roi": [1, 2, 3, 4],
        },
    )

    configs = {
        "config": {"scan": "1"},
        "config_mp": {"scan": "1-3, 5"},
        "config_instr": {"specfile": "experiment.spec"},
        "config_prep": {"prep_option": True},
    }

    result = instrument.create_instr(configs)

    assert isinstance(result, FakeInstrument)
    assert result.scan_ranges == [[1, 3], [5, 5]]
    assert result.det_obj == "fake detector"
    assert created["detector_name"] == "34idcTIM2"
    assert created["detector_params"] == {
        "detector": "34idcTIM2",
        "det_roi": [1, 2, 3, 4],
        "specfile": "experiment.spec",
        "prep_option": True,
    }


def test_aps_34idc_create_instr_uses_config_mp_scan_over_main_scan(
    monkeypatch,
):
    created = {}

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, conf_params):
            self.det_obj = det_obj

    monkeypatch.setattr(instrument, "Diffractometer", lambda: object())
    monkeypatch.setattr(
        instrument.det,
        "create_detector",
        lambda name, params: created.setdefault("params", params) or object(),
    )
    monkeypatch.setattr(instrument, "Instrument_aps_34idc", FakeInstrument)

    configs = {
        "config": {"scan": "2"},
        "config_mp": {"scan": "7, 9-10"},
        "config_instr": {"detector": "34idcTIM1"},
    }

    result = instrument.create_instr(configs)

    assert result.scan_ranges == [[7, 7], [9, 10]]
    assert created["params"]["detector"] == "34idcTIM1"


def test_aps_34idc_create_instr_checks_detector_params_when_requested(
    monkeypatch,
):
    checked = {}

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, conf_params):
            self.det_obj = det_obj

    monkeypatch.setattr(instrument, "Diffractometer", lambda: object())
    monkeypatch.setattr(
        instrument.det,
        "check_mandatory_params",
        lambda name, params: checked.update(name=name, params=params),
    )
    monkeypatch.setattr(
        instrument.det, "create_detector", lambda name, params: object()
    )
    monkeypatch.setattr(instrument, "Instrument_aps_34idc", FakeInstrument)

    configs = {
        "config": {},
        "config_instr": {"detector": "34idcTIM2"},
    }

    instrument.create_instr(configs, need_det=True)

    assert checked["name"] == "34idcTIM2"
    assert checked["params"]["detector"] == "34idcTIM2"


def test_aps_34idc_create_instr_raises_when_detector_is_not_configured():
    configs = {
        "config": {},
        "config_instr": {},
    }

    with pytest.raises(
        ValueError,
        match="detector name not configured and could not be parsed",
    ):
        instrument.create_instr(configs)


def test_aps_34idc_create_instr_raises_when_detector_creation_fails(
    monkeypatch,
):
    monkeypatch.setattr(instrument, "Diffractometer", lambda: object())
    monkeypatch.setattr(
        instrument.det, "create_detector", lambda name, params: None
    )

    configs = {
        "config": {},
        "config_instr": {"detector": "34idcTIM1"},
    }

    with pytest.raises(ValueError, match="failed create 34idcTIM1 detector"):
        instrument.create_instr(configs)