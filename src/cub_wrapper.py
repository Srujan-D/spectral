from ctypes import CDLL, POINTER, Structure, c_double, c_int

if __package__:
    from .paths import WEIGHTS, library
else:
    from paths import WEIGHTS, library


class Metrics(Structure):
    _fields_ = [
        ("s_avg_acc", c_double),
        ("l_avg_acc", c_double),
        ("s_max_acc", c_double),
        ("l_max_acc", c_double),
        ("a_cost", c_double),
    ]

    def __str__(self):
        return "\ns_avg_acc: {0}\nl_avg_acc: {1}".format(
            self._fields_[0][1].value, self._fields_[1][1].value
        )


class Params(Structure):
    _fields_ = [
        ("s_acc_weight", c_double),
        ("s_jerk_weight", c_double),
        ("l_acc_weight", c_double),
        ("l_jerk_weight", c_double),
        ("weight_s_ref", c_double),
        ("weight_ds_ref", c_double),
        ("weight_l_ref", c_double),
        ("weight_dl_ref", c_double),
        ("weight_end_s", c_double),
        ("weight_end_l", c_double),
        ("iteration", c_int),
    ]


cdll = CDLL(library("cub"))

_run_btrapz = cdll.find_traj
_run_btrapz.argtypes = (POINTER(Params),)

_run_btrapz.restype = c_double


def run_btrapz(trial):
    s_acc_weight = trial.suggest_float("s_acc_weight", 0, 50)
    s_jerk_weight = trial.suggest_float("s_jerk_weight", 0, 50)
    l_acc_weight = trial.suggest_float("l_acc_weight", 0, 50)
    l_jerk_weight = trial.suggest_float("l_jerk_weight", 0, 50)

    weight_s_ref = trial.suggest_float("weight_s_ref", 0, 50)
    weight_ds_ref = trial.suggest_float("weight_ds_ref", 0, 50)
    weight_l_ref = trial.suggest_float("weight_l_ref", 0, 50)
    weight_dl_ref = trial.suggest_float("weight_dl_ref", 0, 50)

    weight_end_s = trial.suggest_float("weight_end_s", 0, 50)
    weight_end_l = trial.suggest_float("weight_end_l", 0, 50)

    iteration = 1
    m = _run_btrapz(
        Params(
            s_acc_weight,
            s_jerk_weight,
            l_acc_weight,
            l_jerk_weight,
            weight_s_ref,
            weight_ds_ref,
            weight_l_ref,
            weight_dl_ref,
            weight_end_s,
            weight_end_l,
            iteration,
        )
    )
    return m


def find_traj():
    with WEIGHTS.open() as f:
        lines = f.readlines()
    print(lines)
    lines = lines[0].split("\t")

    s_acc_weight = float(lines[0])
    s_jerk_weight = float(lines[1])
    l_acc_weight = float(lines[2])
    l_jerk_weight = float(lines[3])
    weight_s_ref = float(lines[4])
    weight_ds_ref = float(lines[5])
    weight_l_ref = float(lines[6])
    weight_dl_ref = float(lines[7])
    weight_end_s = float(lines[8])
    weight_end_l = float(lines[9])
    iteration = 1
    a = _run_btrapz(
        Params(
            s_acc_weight,
            s_jerk_weight,
            l_acc_weight,
            l_jerk_weight,
            weight_s_ref,
            weight_ds_ref,
            weight_l_ref,
            weight_dl_ref,
            weight_end_s,
            weight_end_l,
            iteration,
        )
    )
    if a == 100000000000:
        return False
    else:
        return True
