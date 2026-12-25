"""Checks that need no OpenFOAM: the generators rebuild the stored cases, and the results are consistent."""
import csv
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
STEADY = {p.name for p in (ROOT / "cases").iterdir() if (p / "0").is_dir()}
ROWS = {r["case"]: r for r in csv.DictReader(open(ROOT / "results" / "steady_runs.csv"))}


@pytest.mark.parametrize("script, case, arguments", [
    ("gen_case.py", "bli2_mid", ["1", "300"]),
    ("gen_case.py", "bli2_hi", ["1", "650"]),
    ("gen_case2.py", "fine_mid", ["1.5", "300", "0.012", "30", "54", "sst"]),
    ("gen_case2.py", "fine_sa_mid", ["1.5", "300", "0.012", "30", "54", "sa"])])
def test_generator_rebuilds_the_stored_case(tmp_path, script, case, arguments):
    subprocess.run([sys.executable, ROOT / "scripts" / script, case, *arguments], cwd=tmp_path, check=True, capture_output=True)
    files = [p.relative_to(tmp_path / case) for p in (tmp_path / case).rglob("*") if p.is_file()]
    assert len(files) >= 9
    for f in files:
        if f.name != "controlDict":                       # the generator adds monitors that the long runs did not need
            assert (tmp_path / case / f).read_text() == (ROOT / "cases" / case / f).read_text(), f


def test_every_reported_run_has_its_case():
    assert set(ROWS) <= STEADY
    for name, r in ROWS.items():
        text = (ROOT / "cases" / name / "0" / "p").read_text()
        face = text[text.index("aip"):]
        assert float(face[face.index("uniform") + 7:face.index(";", face.index("uniform"))]) == float(r["engine_face_pressure_m2_s2"])


def test_table_is_consistent():
    for r in ROWS.values():
        q = float(r["volume_flow_m2_s"])
        assert q / (50 * 0.06) == pytest.approx(float(r["mass_flow_ratio"]), abs=2e-4)
        assert 1.225 * q == pytest.approx(float(r["mass_flow_kg_s_m"]), abs=2e-3)


def test_meshes_agree_on_the_mass_flow():
    for level in ("low", "mid", "hi"):
        coarse, fine = (float(ROWS[f"{m}_{level}"]["mass_flow_ratio"]) for m in ("bli2", "fine"))
        assert abs(coarse / fine - 1) < 0.016
