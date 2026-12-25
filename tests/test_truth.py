import contextlib
import gzip
from pathlib import Path

import build
import gemmi
import pytest
from build import A
from hypothesis import HealthCheck, given, settings
from hypothesis import strategies as st

from atomparity.truth import FormatError, _tokens, parse, read

ONE = [A("N", 1), A("CA", 2), A("C", 3)]

number = st.integers(-999_999, 999_999).map(lambda n: n / 1000)
atoms = st.lists(
    st.builds(
        A,
        name=st.sampled_from(["N", "CA", "C", "O", "O5'", "H5''"]),
        x=number, y=number, z=number,
        alt=st.sampled_from(["", "A", "B"]),
        number=st.integers(-99, 999),
        icode=st.sampled_from(["", "A", "Z"]),
        chain=st.sampled_from(["A", "B"]),
        comp=st.sampled_from(["ALA", "SER"]),
        occupancy=st.just(1.0),
        model=st.just(1),
        hetero=st.booleans(),
    ),
    min_size=1, max_size=30,
)  # fmt: skip


@settings(
    max_examples=300, deadline=None, suppress_health_check=[HealthCheck.function_scoped_fixture]
)
@given(atoms)
def test_agrees_with_an_independent_cif_tokeniser(tmp_path: Path, sample: list[A]) -> None:
    path = build.cif(tmp_path / "x.cif", sample)
    tags = ["auth_seq_id", "label_alt_id", "label_atom_id", "Cartn_x", "Cartn_y", "Cartn_z"]
    table = gemmi.cif.read(path).sole_block().find("_atom_site.", tags)
    expected = [
        (r.str(0), r.str(1), r.str(2), tuple(round(float(r[i]) * 1000) for i in (3, 4, 5)))
        for r in table
    ]
    assert [(r.residue[2], r.alt, r.name, r.coord) for r in read(path)] == expected


@settings(
    max_examples=300, deadline=None, suppress_health_check=[HealthCheck.function_scoped_fixture]
)
@given(atoms)
def test_both_formats_give_the_same_rows(tmp_path: Path, sample: list[A]) -> None:
    left = read(build.cif(tmp_path / "x.cif", sample))
    right = read(build.pdb(tmp_path / "x.pdb", sample))
    assert left == right


@settings(max_examples=500, deadline=None)
@given(st.text(alphabet="ab'\"# .", max_size=30))
def test_tokeniser_never_raises_or_hangs(line: str) -> None:
    assert all(isinstance(token, str) for token in _tokens(line))


def test_quoting() -> None:
    assert _tokens("""1 "O5'" 'a b' 'it's' "" x#y # note""") == [
        "1", "O5'", "a b", "it's", "", "x#y"
    ]  # fmt: skip


def test_only_first_model(tmp_path: Path) -> None:
    sample = [*ONE, *(a._replace(model=2, x=a.x + 50) for a in ONE)]
    assert len(read(build.cif(tmp_path / "x.cif", sample))) == 3
    assert len(read(build.pdb(tmp_path / "x.pdb", sample))) == 3


def test_rows_wrapped_over_lines(tmp_path: Path) -> None:
    path = Path(build.cif(tmp_path / "x.cif", ONE))
    plain = read(path)
    path.write_text(path.read_text().replace(" 10.00 ", "\n10.00 "))
    assert read(path) == plain


def test_gzip(tmp_path: Path) -> None:
    path = Path(build.cif(tmp_path / "x.cif", ONE))
    packed = tmp_path / "x.cif.gz"
    packed.write_bytes(gzip.compress(path.read_bytes()))
    assert read(packed) == read(path)


@pytest.mark.parametrize(
    ("name", "text"),
    [
        ("x.cif", "data_X\n_entry.id X\n"),
        ("x.cif", "data_X\nloop_\n_atom_site.id\n1\n"),
        (
            "x.cif",
            "data_X\nloop_\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n1 2\n",
        ),
        ("x.pdb", "REMARK nothing here\n"),
        ("x.xyz", "3\n"),
    ],
)
def test_refuses_files_without_usable_atoms(tmp_path: Path, name: str, text: str) -> None:
    path = tmp_path / name
    path.write_text(text)
    with pytest.raises(FormatError):
        read(path)


CIF_TEXT = (Path(__file__).parent / "fixtures" / "6dpp.cif").read_text()
PDB_TEXT = (Path(__file__).parent / "fixtures" / "6dpp.pdb").read_text()


@settings(max_examples=600, deadline=None)
@given(
    st.sampled_from([("cif", CIF_TEXT), ("pdb", PDB_TEXT)]),
    st.integers(0, 6000),
    st.integers(0, 80),
    st.text(max_size=20),
)
def test_damaged_text_is_read_or_refused_never_a_crash(
    source: tuple[str, str], at: int, length: int, junk: str
) -> None:
    kind, text = source
    with contextlib.suppress(FormatError):
        assert parse(text[:at] + junk + text[at + length :], kind)
