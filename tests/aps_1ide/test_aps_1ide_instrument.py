# tests/test_instrument_aps_1ide.py

from types import SimpleNamespace

import pytest

from cohere_beamlines.aps_1ide import instrument as instrument_module


def make_instrument(det_obj=None, diff_obj=None, conf_params=None):
    """Build an instrument without depending on the base class constructor."""
    inst = instrument_module.Instrument_aps_1ide.__new__(
        instrument_module.Instrument_aps_1ide
    )
    inst.det_obj = det_obj
    inst.diff_obj = diff_obj
    inst.conf_params = conf_params or {}
    inst.scan_ranges = None
    return inst


def make_diffractometer():
    return SimpleNamespace(
        sampleaxes_mne=("aero",),
        sampleaxes_name=("AeroTech",),
        detectoraxes_mne=("vff_eta", "vff_r", "vff_eta_offset"),
        detectoraxes_name=("vff_eta", "vff_r", "vff_eta_offset"),
        detectordist_mne="detdist",
        detectordist_name="detdist",
    )


def test_aps_1ide_datainfo4scans_delegates_to_detector():
    detector = SimpleNamespace(dirs4scans=lambda scan_ranges: ["scan-dir"])
    inst = make_instrument(det_obj=detector)
    inst.scan_ranges = [[1, 3], [7, 7]]

    assert inst.datainfo4scans() == ["scan-dir"]


def test_aps_1ide_get_scan_array_delegates_to_detector():
    expected = [1, 2, 3]
    detector = SimpleNamespace(get_scan_array=lambda scan_dir: expected)
    inst = make_instrument(det_obj=detector)

    assert inst.get_scan_array("/data/scan1") is expected


def test_aps_1ide_convert_units_updates_values_in_place():
    inst = make_instrument(diff_obj=make_diffractometer())
    params = {
        "detdist": 250.0,
        "vff_r": 125.0,
        "vff_r_offset": 0.02,
    }

    result = inst.convert_units(params)

    assert result is params
    assert params["detdist"] == pytest.approx(0.25)
    assert params["vff_r"] == pytest.approx(0.145)
    assert params["vff_r_offset"] == 0.02


def test_aps_1ide_parse_metadata_returns_empty_dict_without_specfile():
    inst = make_instrument(
        diff_obj=make_diffractometer(),
        conf_params={"config_instr": {}},
    )

    assert inst.parse_metadata(1) == {}


def test_aps_1ide_parse_metadata_reads_scan_and_motor_metadata(monkeypatch):
    diff = make_diffractometer()
    motor_positions = {
        "INIT_MOPO_AeroTech": 1.1,
        "INIT_MOPO_vff_eta": 2.2,
        "INIT_MOPO_vff_r": 300.0,
        "INIT_MOPO_vff_eta_offset": 4.4,
        "INIT_MOPO_detdist": 500.0,
    }
    scan = SimpleNamespace(
        command="ascan aero 0 10 5",
        init_motor_pos=motor_positions,
        getheader_element=lambda name: "Pilatus:",
    )

    monkeypatch.setattr(
        instrument_module.spec,
        "SPECFile",
        lambda filename: [scan],
    )
    monkeypatch.setattr(
        instrument_module.spec,
        "getspec_scan",
        lambda sf, scan_num, motor_name: ([0, 2, 4, 6, 8, 10],),
    )

    inst = make_instrument(
        diff_obj=diff,
        conf_params={"config_instr": {"specfile": "sample.spec"}},
    )

    result = inst.parse_metadata(1)

    assert result["scanmot"] == "aero"
    assert result["scan_step"] == pytest.approx(2.0)
    assert result["aero"] == 1.1
    assert result["vff_eta"] == 2.2
    assert result["vff_r"] == 300.0
    assert result["vff_eta_offset"] == 4.4
    assert result["detdist"] == 500.0
    assert result["scanmot_posns"] == [0, 2, 4, 6, 8, 10]
    assert result["detector"] == "Pilatus"


def test_aps_1ide_parse_metadata_uses_specfile_keyword_override(monkeypatch):
    opened_files = []

    class FakeSpecFile:
        def __init__(self, filename):
            opened_files.append(filename)

        def __getitem__(self, index):
            raise RuntimeError("stop after confirming the requested file")

    monkeypatch.setattr(instrument_module.spec, "SPECFile", FakeSpecFile)
    inst = make_instrument(
        diff_obj=make_diffractometer(),
        conf_params={"config_instr": {"specfile": "configured.spec"}},
    )

    result = inst.parse_metadata(1, specfile="override.spec")

    assert opened_files == ["override.spec"]
    assert result is None


def test_aps_1ide_parse_metadata_returns_none_when_specfile_cannot_be_opened(
    monkeypatch, capsys
):
    def raise_error(_filename):
        raise OSError("file unavailable")

    monkeypatch.setattr(instrument_module.spec, "SPECFile", raise_error)
    inst = make_instrument(
        diff_obj=make_diffractometer(),
        conf_params={"config_instr": {"specfile": "missing.spec"}},
    )

    assert inst.parse_metadata(1) is None
    output = capsys.readouterr().out
    assert "file unavailable" in output
    assert "Could not parse missing.spec" in output


def test_aps_1ide_create_instr_parses_scan_ranges_and_checks_detector_params(
    monkeypatch,
):
    calls = {}

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, configs):
            calls["det_obj"] = det_obj
            calls["diff_obj"] = diff_obj
            calls["configs"] = configs

    detector = object()
    diffractometer = object()

    monkeypatch.setattr(
        instrument_module, "Diffractometer", lambda: diffractometer
    )
    monkeypatch.setattr(
        instrument_module.det,
        "check_mandatory_params",
        lambda name, params: calls.update(
            checked_detector=(name, params.copy())
        ),
    )
    monkeypatch.setattr(
        instrument_module.det,
        "create_detector",
        lambda name, params: detector,
    )
    monkeypatch.setattr(
        instrument_module, "Instrument_aps_1ide", FakeInstrument
    )

    configs = {
        "config": {"scan": "1, 3-5,8"},
        "config_instr": {"detector": "my_detector"},
        "config_prep": {"some_prep_param": 42},
    }

    result = instrument_module.create_instr(configs, need_det=True)

    assert isinstance(result, FakeInstrument)
    assert result.scan_ranges == [[1, 1], [3, 5], [8, 8]]
    assert calls["det_obj"] is detector
    assert calls["diff_obj"] is diffractometer
    assert calls["checked_detector"] == (
        "my_detector",
        {"detector": "my_detector", "some_prep_param": 42},
    )


def test_aps_1ide_create_instr_skips_detector_check_when_not_needed(monkeypatch):
    calls = {"checked": False}

    monkeypatch.setattr(instrument_module, "Diffractometer", lambda: object())
    monkeypatch.setattr(
        instrument_module.det,
        "check_mandatory_params",
        lambda *_args: calls.update(checked=True),
    )
    monkeypatch.setattr(
        instrument_module.det,
        "create_detector",
        lambda *_args: object(),
    )

    class FakeInstrument:
        def __init__(self, *_args):
            pass

    monkeypatch.setattr(
        instrument_module, "Instrument_aps_1ide", FakeInstrument
    )

    result = instrument_module.create_instr(
        {
            "config": {},
            "config_instr": {"detector": "my_detector"},
        }
    )

    assert isinstance(result, FakeInstrument)
    assert result.scan_ranges is None
    assert calls["checked"] is False


def test_aps_1ide_create_instr_raises_when_detector_is_not_configured():
    with pytest.raises(
        ValueError,
        match="detector name not configured and could not be parsed",
    ):
        instrument_module.create_instr(
            {"config": {}, "config_instr": {}}
        )