# hyperbolic

A PyCBC plugin for incoming hyperbolic black-hole encounters with aligned
spins. Both PyCBC waveform interfaces use the approximant `hyperbolic`.

## Installation

From this directory, with the existing PyCBC and TEOBResumS Dali
environment active, run

```sh
conda activate hyperbolic
python -m pip install --no-build-isolation -e .
```

Open [test_waveform.ipynb](test_waveform.ipynb) with the hyperbolic environment selected as the Jupyter kernel to plot both polarizations. Install `ipykernel` in that environment if needed.

For a fresh environment, install PyCBC and the Python extension from the
TEOBResumS `v1.1.2-Dali` checkout (`python -m pip install ../teobresums/Python`)
first.

## Example

```python
import numpy as np
from pycbc.waveform import get_td_waveform, get_fd_waveform

params = dict(
    approximant="hyperbolic", mass1=30, mass2=30,
    spin1z=0, spin2z=0, distance=500, inclination=np.pi / 3,
    coa_phase=0, mode_array=[(2, 2)], H_hyp=1.02, j_hyp=4.2, r_hyp=100, f_lower=20,
)
hp, hc = get_td_waveform(**params, delta_t=1 / 4096)
hpf, hcf = get_fd_waveform(**params, delta_f=0.25, f_final=1024)
```

Masses are in solar masses, distance in Mpc and angles in radians.
All three encounter parameters are required. `H_hyp` is initial energy
divided by total mass and must exceed one. `j_hyp` is angular momentum
divided by total mass times reduced mass. `r_hyp` is initial separation
in total mass units. Physical validity depends on the combination of
initial conditions. The plugin checks basic ranges only.
Use `mode_array=[(2, 2), (3, 3)]` to add the (3, 3) mode to the
quadrupole.

The time series retains the TEOBResumS samples and ends at zero
like TaylorT4. The final sample is at `-delta_t`. The notebook also shows
time relative to the maximum of sqrt(hp² + hc²).
PyCBC's `f_lower` only cuts frequency-domain bins.

The frequency series uses an FFT with leading zero padding and
no taper. Inspect the endpoints for spectral leakage. The default
sampling rate is at least 4096 Hz and at least twice `f_final`.
An explicit `delta_t` must give an even integer sample count over
1 / delta_f seconds. Reduce `delta_f` if the encounter exceeds this duration.
Omitting `f_final` returns bins through Nyquist.
