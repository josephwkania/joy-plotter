# joy-plotter

[![CI](https://github.com/josephwkania/joy-plotter/actions/workflows/ci.yml/badge.svg)](https://github.com/josephwkania/joy-plotter/actions/workflows/ci.yml)
[![Issues](https://img.shields.io/github/issues/josephwkania/joy-plotter?style=flat-square)](https://github.com/josephwkania/joy-plotter/issues)
[![License](https://img.shields.io/github/license/josephwkania/joy-plotter?style=flat-square)](LICENSE)

Joy Division *Unknown Pleasures* like plots of pulse dynamic spectra.

## Install

`pip install git+https://github.com/josephwkania/joy-plotter.git`

Needs Python 3.11 or newer.

## Examples

`joy-plotter -f example_h5s/cand_tstart_59014.453037564723_tcand_492.0310000_dm_58.26260_snr_147.73700.h5 -z 3`

| Before: cleaned dynamic spectrum | After: `joy-plotter` |
| --- | --- |
| ![Heatmap of the cleaned dynamic spectrum](docs/input.png) | ![Output of the above command](docs/example.png) |

`joy-plotter -f example_h5s/cand_tstart_59048.035549138796_tcand_439.4510000_dm_23.11940_snr_28.39410.h5 --digital`

![Output of the above command](docs/example_digital.png)

Peaks hide the lines behind them; use `--no-fill` to see through them.
`joy-plotter --help` lists all the options.

From Python:

```python
from joy_plotter import joy_plot, load_candidate, prepare

fig = joy_plot(prepare(load_candidate("cand.h5")), z_frac=3)
fig.savefig("cand.png", dpi=400)
```

Need .h5 cand files? Give [Your](https://github.com/thepetabyteproject/your) a try on your fits and filterbanks.

## Development

```
pip install -e . --group dev  # pip 25.1 or newer
pytest
ruff check . && ruff format --check .
```
