import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from matplotlib.image import imread

from joy_plotter import cli

EXAMPLES = sorted((Path(__file__).parents[1] / "example_h5s").glob("*.h5"))


def test_default_name_keeps_dots(cand_file, tmp_path):
    cli.main(["-f", str(cand_file), "-o", str(tmp_path / "new" / "dir")])
    assert (tmp_path / "new" / "dir" / f"{cand_file.stem}.png").is_file()


@pytest.mark.parametrize(
    ("name", "expected"),
    [("a.png", "a.png"), ("a.svg", "a.svg"), ("a", "a.png"), ("a_1.25", "a_1.25.png")],
)
def test_output_name(name, expected):
    assert cli.output_file(Path("x.h5"), Path("out"), name) == Path("out") / expected


def test_flip_reverses_channels(cand_file, tmp_path, monkeypatch):
    seen = []
    real = cli.joy_plot
    monkeypatch.setattr(
        cli, "joy_plot", lambda data, **kw: seen.append(data) or real(data, **kw)
    )
    args = ["-f", str(cand_file), "-o", str(tmp_path)]
    cli.main(args)
    cli.main([*args, "--flip"])
    np.testing.assert_array_equal(seen[0], seen[1][::-1])


@pytest.mark.parametrize("extra", [["-s", "2"], ["-f", "missing.h5"]])
def test_bad_arguments_exit_cleanly(cand_file, extra):
    with pytest.raises(SystemExit) as err:
        cli.main(["-f", str(cand_file), *extra])
    assert err.value.code == 2


def test_help_shows_no_default_for_no_fill():
    text = cli.build_parser().format_help()
    no_fill = text.split("--no-fill")[-1]
    assert "default" not in no_fill
    assert "(default: 7)" in text


def test_module_entry_point():
    subprocess.run([sys.executable, "-m", "joy_plotter", "--version"], check=True)


@pytest.mark.parametrize("options", [[], ["--digital"], ["--no-fill"]])
@pytest.mark.parametrize("example", EXAMPLES[:1], ids=lambda p: p.stem)
def test_example(example, options, tmp_path):
    cli.main(["-f", str(example), "-o", str(tmp_path), "-n", "out.png", *options])
    image = imread(tmp_path / "out.png")
    assert image.shape[:2] == (2000, 2000)
    assert image[..., :3].max() > 0.9
