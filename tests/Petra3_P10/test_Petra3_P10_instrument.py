# tests/test_petra3_p10_instrument.py

import numpy as np
import pytest

import cohere_beamlines.Petra3_P10.instrument as instrument


def test_Petra3_P10_convert_units_converts_detector_distance_to_meters():
    instr = object.__new__(instrument.Instrument_Petra3_P10)
    instr.diff_obj = instrument.Diffractometer()
    params = {"detdist": 1250.0, "other": "unchanged"}

    result = instr.convert_units(params)

    assert result is params
    assert result["detdist"] == pytest.approx(1.25)
    assert result["other"] == "unchanged"


def test_Petra3_P10_parse_metadata_returns_empty_without_data_path():
    instr = object.__new__(instrument.Instrument_Petra3_P10)
    instr.diff_obj = instrument.Diffractometer()
    instr.conf_params = {"config_instr": {}}

    assert instr.parse_metadata(12) == {}


def test_Petra3_P10_parse_metadata_returns_empty_for_missing_data_directory(
    tmp_path, capsys
):
    instr = object.__new__(instrument.Instrument_Petra3_P10)
    instr.diff_obj = instrument.Diffractometer()
    instr.conf_params = {
        "config_instr": {"data_dir": str(tmp_path / "missing"), "sample": "sample"}
    }

    assert instr.parse_metadata(12) == {}
    assert "does not exist" in capsys.readouterr().out


def test_Petra3_P10_parse_metadata_returns_empty_for_missing_scan_directory(
    tmp_path, capsys
):
    instr = object.__new__(instrument.Instrument_Petra3_P10)
    instr.diff_obj = instrument.Diffractometer()
    instr.conf_params = {
        "config_instr": {"data_dir": str(tmp_path), "sample": "sample"}
    }

    assert instr.parse_metadata(12) == {}
    assert "sample_00012" in capsys.readouterr().out


def test_Petra3_P10_parse_metadata_reads_scan_motor_and_motor_positions(
    tmp_path, monkeypatch
):
    (tmp_path / "sample_00012").mkdir()

    class FakeP10Scan:
        def __init__(self, data_dir, sample, scan, pathsave, creat_save_folder):
            assert data_dir == str(tmp_path)
            assert sample == "sample"
            assert scan == 12
            assert pathsave == ""
            assert creat_save_folder is False

        def get_scan_motor(self):
            return "om"

        def get_scan_data(self, motor):
            assert motor == "om"
            return [1.0, 2.0, 4.0]

        def get_motor_pos(self, motor):
            positions = {
                "mu": 10.0,
                "om": 20.0,
                "chi": 30.0,
                "phi": 40.0,
                "gam": 50.0,
                "del": 60.0,
                "_distance": 700.0,
                "fmbenergy": 9000.0,
                "_ccd": "e2500",
            }
            return positions[motor]

    monkeypatch.setattr(instrument.p10sr, "P10Scan", FakeP10Scan)

    instr = object.__new__(instrument.Instrument_Petra3_P10)
    instr.diff_obj = instrument.Diffractometer()
    instr.conf_params = {"config_instr": {}}

    result = instr.parse_metadata(
        12, data_dir=str(tmp_path), sample="sample"
    )

    assert result == {
        "scanmot": "om",
        "scanmot_posns": [1.0, 2.0, 4.0],
        "scan_step": pytest.approx(1.0),
        "mu": 10.0,
        "om": 20.0,
        "chi": 30.0,
        "phi": 40.0,
        "gam": 50.0,
        "del": 60.0,
        "detdist": 700.0,
        "energy": 9000.0,
        "detector": "e2500",
    }


def test_Petra3_P10_parse_metadata_continues_if_detector_motor_is_unavailable(
    tmp_path, monkeypatch, capsys
):
    (tmp_path / "sample_00012").mkdir()

    class FakeP10Scan:
        def __init__(self, *args, **kwargs):
            pass

        def get_scan_motor(self):
            return "om"

        def get_scan_data(self, motor):
            return [1.0, 2.0]

        def get_motor_pos(self, motor):
            if motor == "_ccd":
                raise RuntimeError("detector motor unavailable")
            return 1.0

    monkeypatch.setattr(instrument.p10sr, "P10Scan", FakeP10Scan)

    instr = object.__new__(instrument.Instrument_Petra3_P10)
    instr.diff_obj = instrument.Diffractometer()
    instr.conf_params = {"config_instr": {}}

    result = instr.parse_metadata(
        12, data_dir=str(tmp_path), sample="sample"
    )

    assert "detector" not in result
    assert result["scan_step"] == pytest.approx(0.5)
    assert "detector motor unavailable" in capsys.readouterr().out


def test_Petra3_P10_parse_metadata_uses_config_instr_when_kwargs_are_omitted(
    tmp_path, monkeypatch
):
    (tmp_path / "sample_00012").mkdir()

    class FakeP10Scan:
        def __init__(self, *args, **kwargs):
            pass

        def get_scan_motor(self):
            return "om"

        def get_scan_data(self, motor):
            return [2.0, 4.0]

        def get_motor_pos(self, motor):
            return 1.0

    monkeypatch.setattr(instrument.p10sr, "P10Scan", FakeP10Scan)

    instr = object.__new__(instrument.Instrument_Petra3_P10)
    instr.diff_obj = instrument.Diffractometer()
    instr.conf_params = {
        "config_instr": {"data_dir": str(tmp_path), "sample": "sample"}
    }

    result = instr.parse_metadata(12)

    assert result["scanmot"] == "om"
    assert result["scan_step"] == pytest.approx(1.0)


def test_Petra3_P10_datainfo4scans_delegates_to_detector():
    instr = object.__new__(instrument.Instrument_Petra3_P10)
    instr.det_obj = type(
        "FakeDetector",
        (),
        {"dirs4scans": lambda self, ranges: [("received", ranges)]},
    )()
    instr.scan_ranges = [[1, 3], [5, 5]]

    assert instr.datainfo4scans() == [("received", [[1, 3], [5, 5]])]


def test_Petra3_P10_get_scan_array_delegates_to_detector():
    expected = (np.array([[1, 2]]), [3, 4])
    instr = object.__new__(instrument.Instrument_Petra3_P10)
    instr.det_obj = type(
        "FakeDetector",
        (),
        {"get_scan_array": lambda self, scan_dir: expected},
    )()

    assert instr.get_scan_array("/data/scan") == expected


def test_Petra3_P10_create_instr_parses_scan_ranges_and_builds_instrument(
    monkeypatch,
):
    detector_obj = object()
    created = {}

    monkeypatch.setattr(
        instrument.det, "create_detector", lambda name, params: detector_obj
    )
    monkeypatch.setattr(
        instrument.det,
        "check_mandatory_params",
        lambda name, params: created.setdefault("checked", (name, params.copy())),
    )

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, conf_params):
            created["det_obj"] = det_obj
            created["diff_obj"] = diff_obj
            created["conf_params"] = conf_params

    monkeypatch.setattr(instrument, "Instrument_Petra3_P10", FakeInstrument)

    configs = {
        "config_instr": {"detector": "e2500", "data_dir": "/data"},
        "config": {"scan": "1, 3-5,8"},
        "config_prep": {"sample": "sample"},
    }

    result = instrument.create_instr(configs, need_det=True)

    assert result is not None
    assert result.scan_ranges == [[1, 1], [3, 5], [8, 8]]
    assert created["det_obj"] is detector_obj
    assert isinstance(created["diff_obj"], instrument.Diffractometer)
    assert created["checked"][0] == "e2500"
    assert created["checked"][1]["sample"] == "sample"
    assert configs["config_instr"]["sample"] == "sample"


def test_Petra3_P10_create_instr_rejects_missing_detector_name():
    configs = {"config_instr": {}, "config": {}}

    with pytest.raises(
        ValueError,
        match="detector name not configured and could not be parsed",
    ):
        instrument.create_instr(configs)


def test_Petra3_P10_create_instr_infers_detector_name_from_scan(
    tmp_path, monkeypatch
):
    (tmp_path / "sample_00012").mkdir()

    class FakeP10Scan:
        def __init__(self, data_dir, sample, scan, pathsave, creat_save_folder):
            assert scan == 12
            assert creat_save_folder is True

        def get_motor_pos(self, motor):
            assert motor == "_ccd"
            return "e2500"

    monkeypatch.setattr(instrument.p10sr, "P10Scan", FakeP10Scan)

    detector_obj = object()
    monkeypatch.setattr(
        instrument.det, "create_detector", lambda name, params: detector_obj
    )

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, conf_params):
            self.det_obj = det_obj

    monkeypatch.setattr(instrument, "Instrument_Petra3_P10", FakeInstrument)

    configs = {
        "config_instr": {"data_dir": str(tmp_path), "sample": "sample"},
        "config": {"scan": "12"},
    }

    result = instrument.create_instr(configs)

    assert result.det_obj is detector_obj
    assert result.scan_ranges == [[12, 12]]


def test_Petra3_P10_create_instr_rejects_missing_scan_directory(tmp_path):
    configs = {
        "config_instr": {"data_dir": str(tmp_path), "sample": "sample"},
        "config": {"scan": "12"},
    }

    with pytest.raises(
        ValueError, match="cannot parse det_name, the data/sample path does not exist"
    ):
        instrument.create_instr(configs)