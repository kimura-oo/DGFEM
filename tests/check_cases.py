#!/usr/bin/env python3
"""Run each public DG case and check the time-dependent quantities used in studies."""
import math
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run_case(config, out, *overrides):
    command = [str(ROOT / "run_case.sh"), str(config), "output_root=" + str(out), *overrides]
    log = subprocess.check_output(command, cwd=out, text=True)
    run = Path(log.strip().split("Run directory: ")[-1])
    assert (run / "exit-code").read_text().strip() == "0"
    assert (run / "command.log").stat().st_size
    return run


def convergence(binary, out):
    # Same fixed P1 space, same final time. Only the time discretization changes.
    fields = []
    for steps in (8, 16, 32):
        command = ["python3", str(ROOT / "scripts/prepare_case.py"), str(ROOT / "cases/convecdiff_ldg.cfg"),
                   "p_initial=1", "p_max=1", f"steps={steps}", f"dt={0.008/steps}",
                   "output_stride=100", "output_root=" + str(out)]
        run = Path(subprocess.check_output(command, text=True).strip())
        subprocess.run([binary], cwd=run / "work", stdout=subprocess.DEVNULL, check=True)
        history = (run / "txt_out/L2_error.dat").read_text().splitlines()[1:]
        assert [int(row.split()[0]) for row in history] == [0, steps]
        assert all(math.isfinite(float(row.split()[2])) for row in history)
        assert math.isclose(float(history[-1].split()[1]), 0.008)
        snapshot = (run / "txt_out" / f"result_{steps:05}.txt").read_text().splitlines()[1:]
        fields.append([float(row.split()[5]) for row in snapshot])
    assert len(fields[0]) == len(fields[1]) == len(fields[2]) > 0
    diffs = [math.sqrt(sum((x-y)**2 for x, y in zip(a, b))/len(a))
             for a, b in zip(fields, fields[1:])]
    assert 0 < diffs[1] < diffs[0]/3, f"time refinement did not reduce differences: {diffs}"


with tempfile.TemporaryDirectory(prefix="dg-cases-") as tmp:
    out = Path(tmp)
    for test in ("test_ssprk3", "test_viscous_reference"):
        subprocess.run([ROOT / "build.sh", test, out], check=True)
        subprocess.run([out / test], check=True)
    for config in sorted((ROOT / "cases").glob("*.cfg")):
        name = config.stem
        run = run_case(config, out)
        if name in ("burgers1d", "viscous1d"):
            summary = (run / "res/convergence_summary.dat").read_text().splitlines()
            assert len(summary) == 2
            errors = next((run / "res/Error").glob("*.dat")).read_text().splitlines()[-1].split()
            assert float(errors[0]) > 0
            for reported, last in zip(summary[1].split()[1:3], errors[1:3]):
                assert float(last) > 0 and math.isclose(float(reported), float(last), rel_tol=2e-7)
        else:
            assert (run / "vtk_disc/result_disc_00010.vtk").stat().st_size
        if name == "convecdiff_ldg":
            convergence(run / "bin" / name, out)
            assert not any((run / "debug").iterdir())
            replay = run_case(run / "effective.cfg", out, "steps=1", "debug_output=1")
            assert "steps=1\n" in (replay / "effective.cfg").read_text()
            assert replay != run and (replay / "vtk_disc/result_disc_00001.vtk").exists()
            assert (replay / "debug/neighbor_info.dat").stat().st_size
        if name == "viscous1d":
            # Both meshes use the same final time and the same physical reference.
            coarse_error = float((run / "res/convergence_summary.dat").read_text().splitlines()[-1].split()[1])
            fine = run_case(config, out, "elements=500")
            summary = (fine / "res/convergence_summary.dat").read_text().splitlines()
            fine_error = float(summary[-1].split()[1])
            assert len(summary) == 2 and 0 < fine_error < coarse_error < 2e-4, (coarse_error, fine_error)
        print("Passed", name, flush=True)
