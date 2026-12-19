"""Aligned-spin hyperbolic black-hole encounters for PyCBC."""

import numpy as np
from pycbc.types import FrequencySeries, TimeSeries


def _positive(name, value):
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return value


def _mode_indices(modes):
    if modes is None:
        raise ValueError("mode_array is required")
    indices = set()
    for ell, m in modes:
        if not (2 <= ell <= 8 and 1 <= m <= ell and int(ell) == ell and int(m) == m):
            raise ValueError("Expected integer modes with 1 <= m <= ell and 2 <= ell <= 8")
        indices.add(int(ell * (ell - 1) // 2 + m - 2))
    if not indices:
        raise ValueError("mode_array cannot be empty")
    return sorted(indices)


def hyperbolic_waveform_td(**kwds):
    """Return both polarizations with the series ending at zero seconds."""
    dt = _positive("delta_t", kwds["delta_t"])
    m1 = _positive("mass1", kwds["mass1"])
    m2 = _positive("mass2", kwds["mass2"])
    s1 = float(kwds["spin1z"])
    s2 = float(kwds["spin2z"])
    if any(kwds.get(k, 0) for k in ("spin1x", "spin1y", "spin2x", "spin2y")):
        raise ValueError("Only aligned spins are supported")
    if not (abs(s1) <= 1 and abs(s2) <= 1):
        raise ValueError("Spin magnitudes must be <= 1")
    if m2 > m1:
        m1, m2, s1, s2 = m2, m1, s2, s1

    energy = _positive("H_hyp", kwds["H_hyp"])
    if energy <= 1:
        raise ValueError("Hyperbolic encounters require H_hyp > 1")
    params = dict(
        M=m1 + m2, q=m1 / m2, chi1=s1, chi2=s2,
        distance=_positive("distance", kwds["distance"]),
        inclination=float(kwds["inclination"]),
        coalescence_angle=float(kwds["coa_phase"]),
        use_mode_lm=_mode_indices(kwds["mode_array"]),
        H_hyp=energy, j_hyp=_positive("j_hyp", kwds["j_hyp"]),
        r_hyp=_positive("r_hyp", kwds["r_hyp"]),
        prs_sign_hyp=-1, domain=0, output_hpc="no",
        use_geometric_units="no", interp_uniform_grid="yes", srate_interp=1 / dt,
    )
    import EOBRun_module

    t, hp, hc = EOBRun_module.EOBRunPy(params)
    amplitude = np.hypot(hp, hc)
    if len(t) != len(amplitude) or not np.all(np.isfinite(amplitude)) or not amplitude.any():
        raise ValueError("TEOBResumS returned an invalid waveform")
    epoch = -len(hp) * dt
    return (TimeSeries(hp, delta_t=dt, epoch=epoch),
            TimeSeries(hc, delta_t=dt, epoch=epoch))


def hyperbolic_waveform_fd(**kwds):
    """FFT the full encounter with the series ending at zero."""
    df = _positive("delta_f", kwds["delta_f"])
    low = float(kwds.get("f_lower", 0))
    high = float(kwds.get("f_final") or 0)
    if not (0 <= low < np.inf and 0 <= high < np.inf):
        raise ValueError("Frequency bounds must be finite and nonnegative")
    if kwds.get("delta_t") is None:
        n = 2 * int(np.ceil(max(2048, high) / df))
    else:
        dt = _positive("delta_t", kwds["delta_t"])
        samples = 1 / (dt * df)
        n = round(samples)
        if n % 2 or abs(samples - n) > 1e-6:
            raise ValueError("1 / (delta_t * delta_f) must be an even integer")
    nyquist = n // 2 * df
    high = high or nyquist
    if n < 4 or not low < high <= nyquist:
        raise ValueError("Require f_lower < f_final <= Nyquist and at least four samples")
    dt = 1 / (n * df)
    hp, hc = hyperbolic_waveform_td(**dict(kwds, delta_t=dt))
    if len(hp) > n:
        raise ValueError("Waveform exceeds 1 / delta_f seconds. Reduce delta_f.")
    stop = int(np.floor(high / df)) + 1
    start = int(np.ceil(low / df))

    def transform(series):
        padded = np.pad(series.numpy(), (n - len(series), 0))
        spectrum = np.fft.rfft(padded)[:stop] * dt
        spectrum[:start] = 0
        return FrequencySeries(spectrum, delta_f=df, epoch=-1 / df)

    return transform(hp), transform(hc)
