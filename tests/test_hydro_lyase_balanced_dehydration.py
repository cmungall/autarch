"""Focused tests for balanced hydro-lyase dehydration contexts."""

from __future__ import annotations

from pathlib import Path

import pytest

from autarch.datamodel import Reaction, RheaTerm
from autarch.ontology.hydro_lyase import HydroLyase


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    """Load a cached RHEA reaction by master identifier."""
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = RheaTerm.model_validate_json(line)
        if term.rhea_id == rhea_id:
            assert term.reaction is not None
            return term.reaction
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10196",
        "RHEA:13101",
        "RHEA:16445",
        "RHEA:17281",
        "RHEA:17401",
        "RHEA:17885",
        "RHEA:17957",
        "RHEA:18197",
        "RHEA:18965",
        "RHEA:21720",
        "RHEA:22360",
        "RHEA:22580",
        "RHEA:23056",
        "RHEA:23876",
        "RHEA:24396",
        "RHEA:24848",
        "RHEA:25074",
        "RHEA:36803",
    ],
)
def test_hydro_lyase_accepts_balanced_water_elimination(
    rhea_id: str,
) -> None:
    """Accept balanced water loss with dehydration-associated structure changes."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10436",
        "RHEA:13785",
        "RHEA:18933",
        "RHEA:20724",
        "RHEA:21536",
        "RHEA:21856",
        "RHEA:24144",
        "RHEA:26518",
        "RHEA:26530",
        "RHEA:34691",
    ],
)
def test_hydro_lyase_accepts_coa_thioester_dehydration(
    rhea_id: str,
) -> None:
    """Accept hydroxyacyl-CoA dehydration and reverse hydration rows."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:18173", "RHEA:32203"])
def test_hydro_lyase_accepts_aromatic_amino_alcohol_dehydratase(
    rhea_id: str,
) -> None:
    """Accept octopamine/synephrine-like amino alcohol dehydratases."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:10336", "RHEA:32287"])
def test_hydro_lyase_accepts_hydroxy_polycarboxylate_isomerization(
    rhea_id: str,
) -> None:
    """Accept net dehydration-rehydration hydroxy polycarboxylate rows."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is True


def test_hydro_lyase_accepts_aromatizing_decarboxylating_dehydration() -> None:
    """Accept arogenate-like decarboxylating dehydration rows."""
    reaction = _load_rhea_reaction("RHEA:12536")

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is True


def test_hydro_lyase_accepts_cyanate_hydratase() -> None:
    """Accept the small-inorganic cyanate hydratase stoichiometry."""
    reaction = _load_rhea_reaction("RHEA:11120")

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is True


def test_hydro_lyase_accepts_glucarate_decarboxylating_dehydration() -> None:
    """Accept short sugar-acid decarboxylating dehydration rows."""
    reaction = _load_rhea_reaction("RHEA:24608")

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is True


def test_hydro_lyase_accepts_amino_oxo_acid_dimerizing_dehydration() -> None:
    """Accept porphobilinogen-synthase-like dimerizing dehydration."""
    reaction = _load_rhea_reaction("RHEA:24064")

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is True


def test_hydro_lyase_accepts_ribose_phosphate_uracil_condensation() -> None:
    """Accept pseudouridylate-synthase-like dehydrating condensation."""
    reaction = _load_rhea_reaction("RHEA:18337")

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is True


def test_hydro_lyase_accepts_polyhydroxy_aromatic_ether_hydration() -> None:
    """Accept medicarpin-like aromatic ether ring-opening hydration."""
    reaction = _load_rhea_reaction("RHEA:35407")

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is True


def test_hydro_lyase_accepts_enol_dienoate_hydration() -> None:
    """Accept hydration-direction enol dienoate hydro-lyase rows."""
    reaction = _load_rhea_reaction("RHEA:32535")

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10560",
        "RHEA:15313",
        "RHEA:17961",
        "RHEA:23900",
        "RHEA:28338",
        "RHEA:30675",
        "RHEA:31035",
    ],
)
def test_hydro_lyase_rejects_coa_and_triterpene_boundaries(
    rhea_id: str,
) -> None:
    """Keep adjacent CoA, peroxide, aliphatic amine, and triterpene rows out."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:20069",
        "RHEA:23156",
    ],
)
def test_hydro_lyase_rejects_oxime_to_nitrile_boundaries(
    rhea_id: str,
) -> None:
    """Reject oxime dehydration rows that belong to adjacent C/N chemistry."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydroLyase().check_membership(reaction)

    assert result.is_member is False
