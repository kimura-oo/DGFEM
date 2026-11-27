"""Translate the case file to the positional records consumed by the DG solvers."""
from case_config import prepare


def stage(case):
    solver = case.value("solver")
    one_d = solver in ("burgers1d", "viscous1d")
    if not one_d and solver not in ("linear_dg", "convecdiff_ldg", "burg_ldg"):
        raise ValueError(f"unknown solver: {solver}")
    steps = case.number("steps", int)
    dt = case.number("dt", float)
    p_initial = case.number("p_initial", int)
    p_max = case.number("p_max", int)
    sensor = case.number("d_param", float)
    if steps < 1 or dt <= 0 or not (0 <= p_initial <= p_max <= (5 if one_d else 3)):
        raise ValueError("check steps, dt and the supported polynomial orders")
    if sensor <= 0:
        raise ValueError("d_param must be positive")
    if one_d:
        left = case.number("x_left", float)
        right = case.number("x_right", float)
        elements = case.number("elements", int)
        if left >= right or elements < 1:
            raise ValueError("require x_left < x_right and a positive element count")
        records = [left, right, 1, steps, dt, p_initial, p_max]
        if solver == "viscous1d":
            reynolds = case.number("reynolds", float)
            if reynolds <= 0:
                raise ValueError("reynolds must be positive")
            records.append(reynolds)
        records.extend([sensor, elements])
        path = case.work / "input.dat"
        folders = ["res/Error", "res/initial", "res/end"]
        if solver == "viscous1d":
            folders += ["res/" + str(n) + "%" for n in (10, 20, 40, 60, 80)]
        else:
            folders += ["res/" + str(n) + "quarter" for n in (1, 2, 3)]
    else:
        mesh = case.input_file("mesh", "mesh.msh")
        basis = case.input_file("basis", "gram_coef.dat")
        stride = case.number("output_stride", int, 10)
        debug = case.number("debug_output", int, 0)
        if stride < 1:
            raise ValueError("output_stride must be positive")
        if debug not in (0, 1):
            raise ValueError("debug_output must be 0 or 1")
        records = [1, steps, dt]
        if solver != "linear_dg":
            kappa = case.number("kappa", float)
            if kappa < 0:
                raise ValueError("kappa must be nonnegative")
            records.append(kappa)
        records.extend([p_initial, p_max, sensor, stride, debug])
        data = case.run / "data"
        data.mkdir()
        (data / "file.dat").write_text(f"{mesh}\n{basis}\n../data/inp.dat\n")
        path = data / "inp.dat"
        folders = ["debug", "txt_out", "vtk_disc", "vtk_pmap"]
    for folder in folders:
        (case.run / folder).mkdir(parents=True)
    path.write_text("".join(f"{value}\n" for value in records))


if __name__ == "__main__":
    prepare(stage)
