import os
import subprocess
import sys
from pathlib import Path

import build
import pytest
from build import A

from atomparity.readers import READERS
from atomparity.truth import read

ATOMS = [A("N", 1.25, -3.5, 7), A("CA", 2, 0.001), A("C", 3), A("O5'", 4, comp="DA", number=2)]


@pytest.mark.parametrize("reader", READERS)
def test_reads_plain_files_and_leaves_the_home_folder_alone(reader: str, tmp_path: Path) -> None:
    home = tmp_path / "home"
    home.mkdir()
    paths = [build.cif(tmp_path / "x.cif", ATOMS), build.pdb(tmp_path / "x.pdb", ATOMS)]
    code = "import sys; from atomparity.readers import run\n"
    code += "for p in sys.argv[2:]: print(sorted(run(sys.argv[1], p).coords))"
    done = subprocess.run(
        [sys.executable, "-c", code, reader, *paths],
        env={**os.environ, "HOME": str(home)},
        capture_output=True,
        text=True,
        check=True,
    )
    expected = str(sorted(row.coord for row in read(paths[0])))
    assert done.stdout.splitlines() == [expected, expected]
    written = [p for p in home.rglob("*") if p.is_file() and "matplotlib" not in str(p)]
    assert written == []
