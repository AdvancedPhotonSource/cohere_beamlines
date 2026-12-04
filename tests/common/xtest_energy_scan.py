import numpy as np

import cohere_beamlines.common.instr as instr_module
from cohere_beamlines.common.instr import Instrument


class ConcreteInstrument(Instrument):
    """Minimal concrete subclass for testing Instrument.get_q2."""

    def datainfo4scans(self):
        return None

    def parse_metadata(self, scan):
        return self.metadata.copy()


def test_get_q2_when_scanmot_matches_energy_motor(monkeypatch):
    class FakeQConversion:
        def __init__(self, *args, en):
            self.en = np.asarray(en)

        def init_area(self, *args, **kwargs):
            pass

        def area(self, *args, **kwargs):
            return np.ones((3, 2, 2, 2))

    monkeypatch.setattr(instr_module.xuexp, "QConversion", FakeQConversion)

    class FakeDetector:
        pixelorientation = ("+", "+")
        pixel = (0.1, 0.1)

        def get_beamzero(self):
            return (10, 20)

    class FakeDiffractometer:
        detectoraxes = ('y+', 'x-')
        energymot_mne = "energy_motor"
        sampleaxes = ("x",)
        sampleaxes_mne = ("energy_motor",)
        detectoraxes_mne = ("det_axis",)
        incidentaxis = "z+"
        detectordist_mne = "distance"

    instrument = ConcreteInstrument(
        det_obj=FakeDetector(),
        diff_obj=FakeDiffractometer(),
        conf_params={"config_instr": {}},
    )
    instrument.metadata = {
        "detector": "test-detector",
        "scanmot": "energy_motor",
        "energy_motor": 12.0,
        "scan_step": 0.25,
        "energy": 12.0,
        "det_axis": 0.0,
        "distance": 100.0,
    }

    energy_scan_flags = []
    original_convert_energy = instrument.convert_energy

    def recording_convert_energy(params, energy_scan):
        energy_scan_flags.append(energy_scan)
        return original_convert_energy(params, energy_scan)

    instrument.convert_energy = recording_convert_energy

    q2, qc, params = instrument.get_q2(
        scan=1,
        slices=None,
        roi=[0, 2, 0, 2],
    )

    assert energy_scan_flags == [True]
    np.testing.assert_array_equal(qc.en, np.array([12000.0, 12250.0]))
    assert q2.shape == (3, 2, 2, 2)
    assert params["energy"] == 12000.0