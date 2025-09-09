import numpy as np
from tim_dinamic.core.kernels import compute_effective_properties, forward_wave_response

def test_placeholders_run():
    params = {
        "volume_fractions": [0.5, 0.5],
        "materials": [{"rho":2500.0,"c":4000.0}, {"rho":2700.0,"c":5000.0}]
    }
    eff = compute_effective_properties(2, params)
    angles = np.deg2rad(np.array([0,45,90], dtype=float))
    resp = forward_wave_response("P", eff, angles, 1500.0)
    assert resp.shape == angles.shape
