"""Tests for the EC 1.17 CH/CH2 oxidoreductase parent."""

from autarch.datamodel import Participant, Reaction
from autarch.molecules import (
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_O2,
)
from autarch.ontology.oxidoreductase_acting_on_ch_or_ch2_groups import (
    OxidoreductaseActingOnCHOrCH2Groups,
)

CHEBI_OXIDIZED_2FE2S = "CHEBI:33737"
CHEBI_REDUCED_2FE2S = "CHEBI:33738"


def _p(name: str, chebi_id: str | None = None, count: int = 1) -> Participant:
    return Participant(name=name, chebi_id=chebi_id, count=count)


def test_accepts_nadp_nicotinate_hydroxylation() -> None:
    reaction = Reaction(
        left_participants=[
            _p("nicotinate"),
            _p("NADP(+)", CHEBI_NADP_PLUS),
            _p("water", CHEBI_H2O),
        ],
        right_participants=[
            _p("6-hydroxynicotinate"),
            _p("NADPH", CHEBI_NADPH),
            _p("H(+)", CHEBI_H_PLUS),
        ],
        label="nicotinate + NADP(+) + H2O = 6-hydroxynicotinate + NADPH + H(+)",
    )

    result = OxidoreductaseActingOnCHOrCH2Groups().check_membership(reaction)

    assert result.is_member is True


def test_accepts_azurin_methylphenol_oxidation_without_generic_parent_cofactor() -> (
    None
):
    reaction = Reaction(
        left_participants=[
            _p("4-methylphenol"),
            _p("copper(2+)", "CHEBI:29036", count=4),
            _p("water", CHEBI_H2O),
        ],
        right_participants=[
            _p("copper(1+)", "CHEBI:49552", count=4),
            _p("4-hydroxybenzaldehyde"),
            _p("H(+)", CHEBI_H_PLUS, count=4),
        ],
        label="4-methylphenol + 4 oxidized [azurin] + H2O = 4 reduced [azurin] + 4-hydroxybenzaldehyde + 4 H(+)",
    )

    result = OxidoreductaseActingOnCHOrCH2Groups().check_membership(reaction)

    assert result.is_member is True


def test_accepts_hydroxynicotinate_to_dihydroxynicotinate_oxygenation() -> None:
    reaction = Reaction(
        left_participants=[
            _p("6-hydroxynicotinate"),
            _p("O2", CHEBI_O2),
            _p("water", CHEBI_H2O),
        ],
        right_participants=[
            _p("2,6-dihydroxynicotinate"),
            _p("H2O2"),
        ],
        label="6-hydroxynicotinate + O2 + H2O = 2,6-dihydroxynicotinate + H2O2",
    )

    result = OxidoreductaseActingOnCHOrCH2Groups().check_membership(reaction)

    assert result.is_member is True


def test_accepts_ferredoxin_isoprenoid_diphosphate_hydroxylation() -> None:
    reaction = Reaction(
        left_participants=[
            _p("isopentenyl diphosphate"),
            _p("oxidized [2Fe-2S]-[ferredoxin]", CHEBI_OXIDIZED_2FE2S, count=2),
            _p("water", CHEBI_H2O),
        ],
        right_participants=[
            _p("(2E)-4-hydroxy-3-methylbut-2-enyl diphosphate"),
            _p("reduced [2Fe-2S]-[ferredoxin]", CHEBI_REDUCED_2FE2S, count=2),
            _p("H(+)", CHEBI_H_PLUS, count=2),
        ],
        label=(
            "isopentenyl diphosphate + 2 oxidized [2Fe-2S]-[ferredoxin] + H2O = "
            "(2E)-4-hydroxy-3-methylbut-2-enyl diphosphate + "
            "2 reduced [2Fe-2S]-[ferredoxin] + 2 H(+)"
        ),
    )

    result = OxidoreductaseActingOnCHOrCH2Groups().check_membership(reaction)

    assert result.is_member is True


def test_rejects_hypoxanthine_neighbor_without_xanthine_urate_pair() -> None:
    reaction = Reaction(
        left_participants=[_p("inosine"), _p("O2", CHEBI_O2)],
        right_participants=[
            _p("9-riburonosylhypoxanthine"),
            _p("water", CHEBI_H2O),
            _p("H(+)", CHEBI_H_PLUS),
        ],
        label="inosine + O2 = 9-riburonosylhypoxanthine + H2O + H(+)",
    )

    result = OxidoreductaseActingOnCHOrCH2Groups().check_membership(reaction)

    assert result.is_member is False


def test_rejects_ch_ch_iron_sulfur_nicotinate_neighbor() -> None:
    reaction = Reaction(
        left_participants=[
            _p("1,4,5,6-tetrahydro-6-oxonicotinate"),
            _p("oxidized 2[4Fe-4S]-[ferredoxin]", "CHEBI:33722", count=2),
        ],
        right_participants=[
            _p("6-hydroxynicotinate"),
            _p("reduced 2[4Fe-4S]-[ferredoxin]", "CHEBI:33723", count=2),
            _p("H(+)", CHEBI_H_PLUS, count=2),
        ],
        label=(
            "1,4,5,6-tetrahydro-6-oxonicotinate + oxidized "
            "2[4Fe-4S]-[ferredoxin] = 6-hydroxynicotinate + "
            "reduced 2[4Fe-4S]-[ferredoxin] + 2 H(+)"
        ),
    )

    result = OxidoreductaseActingOnCHOrCH2Groups().check_membership(reaction)

    assert result.is_member is False


def test_rejects_hydroxynicotinate_decarboxylating_oxygenase_neighbor() -> None:
    reaction = Reaction(
        left_participants=[
            _p("6-hydroxynicotinate"),
            _p("NADH"),
            _p("O2", CHEBI_O2),
            _p("H(+)", CHEBI_H_PLUS, count=2),
        ],
        right_participants=[
            _p("2,5-dihydroxypyridine"),
            _p("CO2"),
            _p("NAD(+)"),
            _p("water", CHEBI_H2O),
        ],
        label=(
            "6-hydroxynicotinate + NADH + O2 + 2 H(+) = "
            "2,5-dihydroxypyridine + CO2 + NAD(+) + H2O"
        ),
    )

    result = OxidoreductaseActingOnCHOrCH2Groups().check_membership(reaction)

    assert result.is_member is False


def test_rejects_ferredoxin_conversion_without_ch_ch2_substrate_family() -> None:
    reaction = Reaction(
        left_participants=[
            _p("H2"),
            _p("oxidized [2Fe-2S]-[ferredoxin]", CHEBI_OXIDIZED_2FE2S),
        ],
        right_participants=[
            _p("reduced [2Fe-2S]-[ferredoxin]", CHEBI_REDUCED_2FE2S),
            _p("H(+)", CHEBI_H_PLUS),
        ],
        label="H2 + oxidized [2Fe-2S]-[ferredoxin] = reduced [2Fe-2S]-[ferredoxin] + H(+)",
    )

    result = OxidoreductaseActingOnCHOrCH2Groups().check_membership(reaction)

    assert result.is_member is False
