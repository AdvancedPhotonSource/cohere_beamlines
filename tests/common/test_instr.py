import numpy as np
import pytest

import cohere_beamlines.common.instr as instr


class DummyInstrument(instr.Instrument):
    def datainfo4scans(self):
        return {}

    def parse_metadata(self, scan):
        return {
            "detector": "detector-1",
            "dist": 0.5,
            "scanmot": "th",
            "energy": 8000,
            "th": 1.0,
            "chi": 2.0,
            "delta": 3.0,
        }


class DummyDetector:
    def __init__(self):
        self.pixelorientation = ("z+", "y+")
        self.pixel = (0.1, 0.1)

    def get_scan_array(self, scan_dir):
        return np.array([1, 2, 3])

    def get_beamzero(self):
        return (10, 20)


class DummyDiffractometer:
    detectordist_mne = "dist"
    sampleaxes_mne = ["th", "chi"]
    detectoraxes_mne = ["delta"]
    sampleaxes = ["z+", "y+"]
    detectoraxes = ["x+"]
    incidentaxis = np.array([1.0, 0.0, 0.0])
    energymot_mne = "enr"


@pytest.fixture
def instrument():
    return DummyInstrument(
        det_obj=DummyDetector(),
        diff_obj=DummyDiffractometer(),
        conf_params={"config_instr": {}},
    )


def test_get_scan_array_delegates_to_detector(instrument):
    result = instrument.get_scan_array("/some/scan/directory")

    np.testing.assert_array_equal(result, [1, 2, 3])


def test_convert_units_returns_params_unchanged(instrument):
    params = {"energy": 8000, "th": 1.0}

    result = instrument.convert_units(params)

    assert result is params


def test_check_params_accepts_complete_parameters(instrument):
    params = instrument.parse_metadata(scan=1)

    # Should not raise.
    instrument.check_params(params, slices=None)


@pytest.mark.parametrize(
    ("missing_key", "expected_message"),
    [
        ("detector", "detector name not parsed from metadata and not configured"),
        ("dist", "dist not parsed from metadata and not configured"),
        ("scanmot", "scanmot not parsed from metadata and not configured"),
        ("energy", "energy not parsed from metadata and not configured"),
        ("chi", "chi not parsed from metadata and not configured"),
        ("delta", "delta not parsed from metadata and not configured"),
    ],
)
def test_check_params_raises_for_missing_required_parameter(
    instrument, capsys, missing_key, expected_message
):
    params = instrument.parse_metadata(scan=1)
    del params[missing_key]

    with pytest.raises(KeyError, match=expected_message):
        instrument.check_params(params, slices=None)

    assert expected_message in capsys.readouterr().out


def test_convert_energy_converts_kev_to_ev_and_scanned_values(instrument):
    params = {
        "energy": 8.0,
        "scan_step": 0.25,
        "scanmot_posns": np.array([8.0, 8.25]),
    }

    result = instrument.convert_energy(params, energy_scan=True)

    assert result is params
    assert params["energy"] == 8000.0
    assert params["scan_step"] == 250.0
    np.testing.assert_array_equal(params["scanmot_posns"], [8000.0, 8250.0])


def test_convert_energy_leaves_ev_values_unscaled(instrument):
    params = {"energy": 8000.0, "scan_step": 2.0}

    instrument.convert_energy(params, energy_scan=True)

    assert params["energy"] == 8000.0
    assert params["scan_step"] == 2.0


@pytest.mark.parametrize("energy", [0, -1, -100])
def test_convert_energy_rejects_nonpositive_energy(instrument, energy):
    with pytest.raises(ValueError, match="energy must be positive"):
        instrument.convert_energy({"energy": energy}, energy_scan=False)


def test_get_q2_builds_conversion_and_returns_q_array(instrument, monkeypatch):
    expected_q2 = np.arange(24).reshape(3, 2, 2, 2)

    class FakeQConversion:
        def __init__(self, sampleaxes, detectoraxes, incidentaxis, en):
            self.sampleaxes = sampleaxes
            self.detectoraxes = detectoraxes
            self.incidentaxis = incidentaxis
            self.en = en
            self.init_area_args = None
            self.area_args = None

        def init_area(self, *args, **kwargs):
            self.init_area_args = (args, kwargs)

        def area(self, *args, **kwargs):
            print('area, args, kwargs', args, kwargs)
            self.area_args = (args, kwargs)
            return expected_q2

    fake_qc = None

    def make_qconversion(*args, **kwargs):
        nonlocal fake_qc
        fake_qc = FakeQConversion(*args, **kwargs)
        return fake_qc

    monkeypatch.setattr(instr.xuexp, "QConversion", make_qconversion)

    # An energy scan with energy reported in keV. The implementation converts
    # both energy and scan_step to eV before constructing the conversion.
    instrument.parse_metadata = lambda scan: {
        "detector": "detector-1",
        "dist": 0.5,
        "scanmot": "enr",
        "enr": 8000.0,
        "energy": 8.0,
        "scan_step": 0.2,
        "delta": 3.0,
    }
    instrument.diff_obj.sampleaxes_mne = ["enr"]
    roi = [1, 3, 4, 6]

    q2, qc, params = instrument.get_q2(
        scan=12,
        slices=None,
        roi=roi,
    )

    np.testing.assert_array_equal(q2, expected_q2)
    assert qc is fake_qc
    assert params["energy"] == 8000.0
    assert params["scan_step"] == 200.0

    print('fake_qc.area_args',fake_qc.area_args)

    np.testing.assert_array_equal(fake_qc.en, [8000.0, 8200.0])
    np.testing.assert_array_equal(fake_qc.area_args[0][0], [8000.0, 8200.0])
    assert fake_qc.area_args[1] == {"deg": True}

    init_args, init_kwargs = fake_qc.init_area_args
    assert init_kwargs["distance"] == 0.5
    assert init_kwargs["roi"] == roi
    assert init_args[:6] == ("z+", "y+", 10, 20, 0, 0)


def test_convert_energy_scales_scan_values_only_for_energy_scans(instrument):
    params = {
        "energy": 8.0,
        "scan_step": 0.2,
        "scanmot_posns": np.array([8.0, 8.2]),
    }

    instrument.convert_energy(params, energy_scan=False)

    assert params["energy"] == 8000.0
    assert params["scan_step"] == 0.2
    np.testing.assert_array_equal(params["scanmot_posns"], [8.0, 8.2])


def test_get_q2_energy_scan_uses_converted_energy_positions(instrument, monkeypatch):
    class FakeQConversion:
        def __init__(self, sampleaxes, detectoraxes, incidentaxis, en):
            self.en = en
            self.area_args = None

        def init_area(self, *args, **kwargs):
            pass

        def area(self, *args, **kwargs):
            self.area_args = (args, kwargs)
            return np.zeros((3, 2, 2, 1))

    fake_qc = None

    def make_qconversion(*args, **kwargs):
        nonlocal fake_qc
        fake_qc = FakeQConversion(*args, **kwargs)
        return fake_qc

    monkeypatch.setattr(instr.xuexp, "QConversion", make_qconversion)

    instrument.diff_obj.sampleaxes_mne = ["enr"]
    instrument.parse_metadata = lambda scan: {
        "detector": "detector-1",
        "dist": 0.5,
        "scanmot": "enr",
        "enr": 8.0,
        "energy": 8.0,
        "scan_step": 0.2,
        "scanmot_posns": np.array([8.0, 8.2, 8.4]),
        "delta": 3.0,
    }

    q2, qc, params = instrument.get_q2(
        scan=12,
        slices="all",
        roi=[1, 3, 4, 6],
    )

    assert qc is fake_qc
    assert params["energy"] == 8000.0
    assert params["scan_step"] == 200.0
    np.testing.assert_array_equal(
        params["scanmot_posns"], [8000.0, 8200.0, 8400.0]
    )
    np.testing.assert_array_equal(fake_qc.en, [8000.0, 8200.0])
    np.testing.assert_array_equal(
        fake_qc.area_args[0][0], [8000.0, 8200.0, 8400.0]
    )
    assert fake_qc.area_args[1] == {"deg": True}
    assert q2.shape == (3, 2, 2)
