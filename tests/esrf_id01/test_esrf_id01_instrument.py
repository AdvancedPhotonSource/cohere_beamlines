import h5py
import numpy as np
import pytest

from cohere_beamlines.esrf_id01 import instrument


class FakeDiffractometer:
    sampleaxes_mne = ("mu", "eta", "phi")
    detectoraxes_mne = ("nu", "delta")
    detectordist_mne = "detdist"
    detectordist_name = "distance"


def make_metadata_file(path, scan=1, title="ascan mu 0 1 3"):
    """Create a minimal HDF5 file containing ID01 scan metadata."""
    with h5py.File(path, "w") as h5f:
        scan_group = h5f.create_group(f"{scan}.1")
        scan_group.create_dataset(
            "title", data=np.bytes_(title)
        )

        positioners = scan_group.create_group("instrument/positioners")
        positioners.create_dataset("mu", data=[1.0, 2.0, 3.0])
        positioners.create_dataset("eta", data=4.0)
        positioners.create_dataset("phi", data=5.0)
        positioners.create_dataset("nu", data=6.0)
        positioners.create_dataset("delta", data=7.0)

        scan_group.create_dataset(
            "instrument/mpxgaas/distance", data=8.0
        )
        scan_group.create_dataset(
            "instrument/monochromator/Energy", data=9.0
        )


def test_serf_id01_parse_metadata_reads_scan_values(tmp_path):
    h5file = tmp_path / "scan.h5"
    make_metadata_file(h5file)

    obj = instrument.Instrument_esrf_id01.__new__(
        instrument.Instrument_esrf_id01
    )
    obj.conf_params = {
        "config_instr": {
            "h5file": str(h5file),
            "detector": "mpxgaas",
        }
    }
    obj.diff_obj = FakeDiffractometer()

    result = obj.parse_metadata(1)

    assert result["detector"] == "mpxgaas"
    assert result["scanmot"] == "mu"
    assert result["scanmot_posns"].tolist() == [1.0, 2.0, 3.0]
    assert result["mu"] == 2.0
    assert result["eta"] == 4.0
    assert result["phi"] == 5.0
    assert result["nu"] == 6.0
    assert result["delta"] == 7.0
    assert result["detdist"] == 8.0
    assert result["energy"] == 9.0


def test_serf_id01_parse_metadata_rejects_unknown_scan_type(
    tmp_path, capsys
):
    h5file = tmp_path / "scan.h5"
    make_metadata_file(h5file, title="mesh mu 0 1 3")

    obj = instrument.Instrument_esrf_id01.__new__(
        instrument.Instrument_esrf_id01
    )
    obj.conf_params = {
        "config_instr": {
            "h5file": str(h5file),
            "detector": "mpxgaas",
        }
    }
    obj.diff_obj = FakeDiffractometer()

    with pytest.raises(IOError, match="Unknown scan type: mesh"):
        obj.parse_metadata(1)

    assert "Unknown scan type: mesh" in capsys.readouterr().out


def test_serf_id01_datainfo4scans_delegates_to_detector():
    expected = [[(1, "1.1/measurement/mpxgaas")]]
    scan_ranges = [[1, 1]]

    class FakeDetector:
        def nodes4scans(self, received_ranges):
            assert received_ranges is scan_ranges
            return expected

    obj = instrument.Instrument_esrf_id01.__new__(
        instrument.Instrument_esrf_id01
    )
    obj.det_obj = FakeDetector()
    obj.scan_ranges = scan_ranges

    assert obj.datainfo4scans() == expected


def test_serf_id01_get_scan_array_delegates_to_detector():
    expected = (np.ones((2, 3, 4)), [0, 0])
    scan_node = "1.1/measurement/mpxgaas"

    class FakeDetector:
        def get_scan_array(self, received_node):
            assert received_node == scan_node
            return expected

    obj = instrument.Instrument_esrf_id01.__new__(
        instrument.Instrument_esrf_id01
    )
    obj.det_obj = FakeDetector()

    result = obj.get_scan_array(scan_node)

    np.testing.assert_array_equal(result[0], expected[0])
    assert result[1] == expected[1]


def test_serf_id01_create_instr_requires_h5file():
    with pytest.raises(ValueError, match="h5file file must be provided"):
        instrument.create_instr(
            {"config_instr": {"detector": "mpxgaas"}}
        )


def test_serf_id01_create_instr_requires_existing_h5file(tmp_path):
    missing_file = tmp_path / "missing.h5"

    with pytest.raises(
        ValueError, match=f"h5file {missing_file} does not exist"
    ):
        instrument.create_instr(
            {
                "config_instr": {
                    "h5file": str(missing_file),
                    "detector": "mpxgaas",
                }
            }
        )


def test_serf_id01_create_instr_requires_detector(tmp_path):
    h5file = tmp_path / "scan.h5"
    h5file.touch()

    with pytest.raises(ValueError, match="detector must be provided"):
        instrument.create_instr(
            {"config_instr": {"h5file": str(h5file)}}
        )


def test_serf_id01_create_instr_parses_scan_ranges_and_prep_config(
    tmp_path, monkeypatch
):
    h5file = tmp_path / "scan.h5"
    h5file.touch()

    configs = {
        "config_instr": {
            "h5file": str(h5file),
            "detector": "mpxgaas",
        },
        "config_prep": {"roi": [0, 10, 0, 10]},
        "config": {"scan": "1-3, 5,7-8"},
    }
    detector_obj = object()
    created = {}

    class FakeInstrument:
        def __init__(self, det_obj, diff_obj, received_configs):
            created["det_obj"] = det_obj
            created["diff_obj"] = diff_obj
            created["configs"] = received_configs
            self.scan_ranges = None

    def fake_create_detector(detector_name, params):
        created["detector_name"] = detector_name
        created["detector_params"] = params
        return detector_obj

    monkeypatch.setattr(instrument, "Instrument_esrf_id01", FakeInstrument)
    monkeypatch.setattr(instrument.det, "create_detector", fake_create_detector)

    result = instrument.create_instr(configs)

    assert result.scan_ranges == [[1, 3], [5, 5], [7, 8]]
    assert created["detector_name"] == "mpxgaas"
    assert created["det_obj"] is detector_obj
    assert created["detector_params"]["roi"] == [0, 10, 0, 10]
    assert created["configs"] is configs