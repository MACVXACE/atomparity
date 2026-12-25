from hypothesis import given, settings
from hypothesis import strategies as st

from atomparity.compare import judge
from atomparity.truth import Row


def row(name: str, x: int, alt: str = "", number: str = "1", comp: str = "ALA") -> Row:
    return Row(("A", "A", number, ""), alt, comp, name, (x, 0, 0), True)


# residue 1 is ordered; residue 2 has conformers A and B, and only B has CG
ROWS = [
    row("N", 0), row("CA", 10),
    row("N", 100, number="2"),
    row("CA", 110, "A", "2"), row("CB", 120, "A", "2"),
    row("CA", 210, "B", "2"), row("CB", 220, "B", "2"), row("CG", 230, "B", "2"),
]  # fmt: skip
ORDERED, SHARED, IN_A, IN_B = ROWS[:2], ROWS[2:3], ROWS[3:5], ROWS[5:]


def coords(rows: list[Row]) -> list[tuple[int, int, int]]:
    return [r.coord for r in rows]


def test_every_sensible_policy_passes() -> None:
    for kept in (ROWS, ORDERED + SHARED + IN_A, ORDERED + SHARED + IN_B):
        verdict = judge(ROWS, coords(kept))
        assert verdict.ok and verdict.mixed == 0


def test_lost_residue() -> None:
    verdict = judge(ROWS, coords(ORDERED))
    assert verdict.lost == ["A/ALA2"] and verdict.lost_polymer == 1 and not verdict.ok


def test_incomplete_residue() -> None:
    verdict = judge(ROWS, coords(ORDERED + SHARED))
    assert verdict.partial == ["A/ALA2"] and verdict.lost == [] and not verdict.ok


def test_mixed_conformers_are_described_but_not_failed() -> None:
    mixture = ORDERED + SHARED + [IN_A[0], IN_B[1], IN_B[2]]
    verdict = judge(ROWS, coords(mixture))
    assert verdict.ok and verdict.mixed == 1


def test_invented_atom() -> None:
    verdict = judge(ROWS, [*coords(ROWS), (999, 999, 999)])
    assert verdict.invented == 1 and not verdict.ok


def test_one_rounding_step_is_tolerated_but_two_are_not() -> None:
    rows = [row("N", 0)]
    assert judge(rows, [(1, -1, 0)]).ok
    assert judge(rows, [(2, 0, 0)]).invented == 1


@settings(deadline=None)
@given(st.sets(st.integers(0, len(ROWS) - 1)))
def test_against_brute_force(kept: set[int]) -> None:
    verdict = judge(ROWS, [ROWS[i].coord for i in sorted(kept)])
    lost = [n for n in "12" if not any(ROWS[i].residue[2] == n for i in kept)]
    assert [name[-1] for name in verdict.lost] == lost
    assert verdict.invented == 0
    # adding the atoms that were left out must always repair the verdict
    assert judge(ROWS, coords(ROWS)).ok


@settings(deadline=None)
@given(st.permutations(range(len(ROWS))))
def test_order_does_not_matter(order: list[int]) -> None:
    assert judge(ROWS, [ROWS[i].coord for i in order]) == judge(ROWS, coords(ROWS))
