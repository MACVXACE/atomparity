"""The workaround for ProDy users must satisfy the same rules the readers are judged by."""

import importlib.util
from pathlib import Path

import build
import prody
import pytest
from build import A

from atomparity.compare import judge
from atomparity.readers import _quantise
from atomparity.truth import read

SOURCE = Path(__file__).parents[1] / "examples" / "prody_one_conformer.py"
spec = importlib.util.spec_from_file_location("example", SOURCE)
assert spec and spec.loader
example = importlib.util.module_from_spec(spec)
spec.loader.exec_module(example)


def residue(number: int, start: float, alt: str = "", occupancy: float = 1.0) -> list[A]:
    names = ("N", "CA", "C")
    return [A(n, start + i, number=number, alt=alt, occupancy=occupancy)
            for i, n in enumerate(names)]  # fmt: skip


ONE_MODEL = [
    *residue(1, 0),
    *residue(2, 10, "B", 0.7), *residue(2, 20, "C", 0.3),
    *residue(3, 30, "A", 0.2), *residue(3, 40, "B", 0.8),
]  # fmt: skip
TWO_MODELS = [*ONE_MODEL, *(a._replace(model=2, x=a.x + 100) for a in ONE_MODEL)]


@pytest.mark.parametrize("write", [build.cif, build.pdb])
@pytest.mark.parametrize("atoms", [ONE_MODEL, TWO_MODELS])
def test_keeps_the_most_occupied_conformer(write, atoms, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
    prody.LOGGER.verbosity = "none"
    path = write(tmp_path / f"x.{write.__name__}", atoms)
    coords = _quantise(example.parse(path).getCoords())
    assert [c[0] for c in coords] == [0, 1000, 2000, 10000, 11000, 12000, 40000, 41000, 42000]
    verdict = judge(read(path), coords)
    assert verdict.ok and verdict.mixed == 0
