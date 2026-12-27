"""Command line interface."""

import argparse
from collections.abc import Sequence
from pathlib import Path

from matplotlib.backend_bases import FigureCanvasBase

from joy_plotter import __version__
from joy_plotter.plotting import joy_plot
from joy_plotter.processing import load_candidate, prepare


def smooth_window(value: str) -> int:
    window = int(value)
    if window < 3:
        raise argparse.ArgumentTypeError("must be at least 3")
    return window


class HelpFormatter(argparse.ArgumentDefaultsHelpFormatter):
    """Show defaults, except for flags that switch something off."""

    def _get_help_string(self, action: argparse.Action) -> str | None:
        if action.const is False:
            return action.help
        return super()._get_help_string(action)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="joy-plotter",
        description="Plot pulse dynamic spectra as lines.",
        formatter_class=HelpFormatter,
    )
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument(
        "-f", "--file", type=Path, help=".h5 file to plot", required=True
    )
    parser.add_argument(
        "-o", "--output_path", type=Path, help="directory for the output", default="."
    )
    parser.add_argument(
        "-n",
        "--name",
        help="name of the output file, the extension sets the format "
        "(default: input name with .png)",
        default=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-s",
        "--smooth",
        type=smooth_window,
        help="number of time samples to smooth over",
        default=7,
    )
    parser.add_argument(
        "-z", "--z_frac", type=float, help="height of the lines", default=10
    )
    parser.add_argument(
        "-t",
        "--taper",
        type=float,
        help="illumination taper, 0=no taper, 1=full taper",
        default=0.8,
    )
    parser.add_argument("--flip", action="store_true", help="flip the frequency order")
    parser.add_argument("--digital", action="store_true", help="use discrete levels")
    parser.add_argument(
        "--no-fill",
        dest="fill",
        action="store_false",
        help="let lines show through the peaks in front of them",
    )
    return parser


def output_file(file: Path, output_path: Path, name: str | None) -> Path:
    """Candidate names are full of dots, so only trust known extensions."""
    name = name or file.stem
    extension = Path(name).suffix.lower().removeprefix(".")
    if extension not in FigureCanvasBase.get_supported_filetypes():
        name += ".png"
    return output_path / name


def main(argv: Sequence[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        freq_time = prepare(load_candidate(args.file), smooth=args.smooth)
    except (OSError, ValueError) as err:
        parser.error(str(err))
    if args.flip:
        freq_time = freq_time[::-1]

    fig = joy_plot(
        freq_time,
        z_frac=args.z_frac,
        taper=args.taper,
        digital=args.digital,
        fill=args.fill,
    )
    out = output_file(args.file, args.output_path, getattr(args, "name", None))
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=400)
    print(f"Saved {out}")
