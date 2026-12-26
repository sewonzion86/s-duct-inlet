# Boundary-layer-ingesting S-duct inlet

[![OpenFOAM v1912](https://github.com/sewonzion86/s-duct-inlet/actions/workflows/openfoam.yml/badge.svg)](https://github.com/sewonzion86/s-duct-inlet/actions/workflows/openfoam.yml)
[![tests](https://github.com/sewonzion86/s-duct-inlet/actions/workflows/tests.yml/badge.svg)](https://github.com/sewonzion86/s-duct-inlet/actions/workflows/tests.yml)

An engine that takes in the slow air close to the aircraft skin can save fuel, but its inlet has to live with that air. This study follows it through a flush opening, 60 mm high, and an S-shaped duct down to the engine face.

![Air speed through the inlet](images/speed.png)

![Total pressure through the inlet](images/total_pressure.png)

## Results at 50 m/s

| | Fine mesh |
|---|---:|
| Total pressure that reaches the engine face | 79 to 80% of the free stream |
| Share of the oncoming air that is captured | 58 to 91% |
| Change in mass flow between the two meshes | below 1.6% |

Most of the loss is already in the boundary layer when it enters. The rest grows with the square of the duct speed, as wall friction does.

![Pressure recovery and distortion against mass flow](images/recovery.png)

## The cases run again on GitHub

After every change to the set-up, a GitHub server calculates the seven steady cases from scratch and compares them with the report. All 21 values below come back unchanged to three digits.

| Case | Mesh | Turbulence model | Mass flow ratio | Pressure recovery | Distortion DC60 |
|---|---|---|---:|---:|---:|
| `bli2_hi` | coarse | k-ω SST | 0.586 | 0.808 | 0.363 |
| `bli2_mid` | coarse | k-ω SST | 0.774 | 0.818 | 0.336 |
| `bli2_low` | coarse | k-ω SST | 0.917 | 0.804 | 0.310 |
| `fine_hi` | fine | k-ω SST | 0.577 | 0.796 | 0.374 |
| `fine_mid` | fine | k-ω SST | 0.764 | 0.804 | 0.365 |
| `fine_low` | fine | k-ω SST | 0.907 | 0.788 | 0.345 |
| `fine_sa_mid` | fine | Spalart-Allmaras | 0.752 | 0.778 | 0.356 |

`hi`, `mid` and `low` stand for the back-pressure at the engine face.

## Method

- OpenFOAM v1912, two-dimensional and incompressible, with meshes of 33,200 and 71,190 cells.
- k-ω SST for three back-pressures, Spalart-Allmaras as a second opinion, and one run in time.

![Shape of the duct](images/shape.png)

## Run it

OpenFOAM v1912 is part of the Ubuntu archive. One steady case takes a few minutes.

```bash
sudo apt-get install openfoam
pip install -r requirements.txt
./run/run_steady.sh fine_mid
python scripts/post.py cases/fine_mid fine_mid
python scripts/compare.py rep_fine_mid.json
```

`./run/run_all.sh` calculates every case, including the runs in time. `python -m pytest -q` checks that the generators still write exactly the stored cases.

| Path | Content |
|---|---|
| `cases/` | The OpenFOAM cases of the study |
| `scripts/gen_case.py`, `gen_case2.py` | Write the coarse and the fine cases from the shape of the duct |
| `scripts/post.py`, `compare.py` | Mass flow, recovery and distortion, and the comparison with the report |
| `scripts/urans_post.py`, `urans_fig.py` | The same for the run in time |
| `cad/s-duct-domain.step` | Flow domain as a CAD solid, in millimetres, for Fluent or SolidWorks |
| `scripts/blockmesh2step.py` | Writes such a solid from any `blockMeshDict` |
| `results/steady_runs.csv` | The values of the report |
| `reports/s-duct-inlet-cfd-report.pdf` | The full report |

## Limits

- A real S-duct is three-dimensional. Its bends create swirl that this model cannot show.
- The run in time gives a recovery of 0.88 in the report and 0.90 when it runs again on GitHub, at a slightly lower mass flow. Both leave almost no room for friction, so I report them but do not use them.
- The next step is a three-dimensional, compressible calculation.

---

Sewon Zion S, B.E. Aeronautical Engineering. More projects: [github.com/sewonzion86](https://github.com/sewonzion86)
