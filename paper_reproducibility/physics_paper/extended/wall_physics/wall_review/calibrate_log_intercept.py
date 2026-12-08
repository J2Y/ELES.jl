"""Calibrate a particular damped eddy viscosity to an ideal smooth-wall log intercept.

This is a scalar, constant-stress equilibrium calculation, not an Ekman or DNS
validation. For kappa=0.4, y+=u* z/nu, and model parameter A+,

    nu_t/nu = kappa y+ [1-exp(-y+/A+)]^2,
    dU+/dy+ = 1/(1+nu_t/nu).

The target B=5.2 is chosen as an illustrative smooth-wall log-law intercept.
It need not be appropriate for all Reynolds numbers or atmospheric surfaces.
The resulting A+ is for damping the eddy viscosity directly; the conventional
van Driest value A+=26 applies to a mixing-length damping construction and
should not be identified with it.
"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

KAPPA = 0.4
B_TARGET = 5.2


def slope(yplus, aplus):
    damping = -np.expm1(-yplus / aplus)
    return 1.0 / (1.0 + KAPPA * yplus * damping * damping)


def intercept_infinite(aplus):
    """Integrate the log-law-subtracted tail after t=1/y+ substitution."""
    first = quad(lambda y: slope(y, aplus), 0.0, 1.0,
                 epsabs=1e-12, epsrel=1e-12)[0]

    def inverse_tail(t):
        if t == 0:
            return -1 / KAPPA**2
        e = np.exp(-1 / (aplus * t))
        one_minus_d2 = 2 * e - e * e
        d2 = 1 - one_minus_d2
        return (KAPPA * one_minus_d2 - t) / (KAPPA * t * (t + KAPPA * d2))

    return first + quad(inverse_tail, 0.0, 1.0, epsabs=1e-11,
                        epsrel=1e-11, limit=300)[0]


def intercept_at(aplus, yplus):
    integral = quad(lambda y: slope(y, aplus), 0.0, yplus,
                    epsabs=1e-10, epsrel=1e-11, limit=400)[0]
    return integral, integral - np.log(yplus) / KAPPA


if __name__ == "__main__":
    aplus = brentq(lambda a: intercept_infinite(a) - B_TARGET,
                   10.0, 22.0, xtol=5e-13)
    checks = {}
    for yplus in (100., 1000., 10000., 100000., 1000000.):
        uplus, B = intercept_at(aplus, yplus)
        checks[str(yplus)] = {"uplus": uplus, "apparent_B": B}
    data = {
        "model": "constant-stress scalar equilibrium with direct squared-damping eddy viscosity",
        "kappa": KAPPA,
        "target_B_infinite": B_TARGET,
        "calibrated_Aplus": aplus,
        "computed_B_infinite": intercept_infinite(aplus),
        "B_infinite_for_Aplus_26": intercept_infinite(26.0),
        "finite_height_checks": checks,
        "limitations": "B is prescribed, not measured; no roughness, pressure-gradient or Ekman-flow validation is performed.",
    }
    out = Path(__file__).with_name("calibrated_log_intercept.json")
    out.write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps(data, indent=2))
