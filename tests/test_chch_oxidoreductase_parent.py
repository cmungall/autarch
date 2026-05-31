"""Focused tests for the CH-CH oxidoreductase parent boundary."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.oxidoreductase_acting_on_the_ch_ch_group_of_donors import (
    OxidoreductaseActingOnTheCHCHGroupOfDonors,
)


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    """Load a cached RHEA reaction by master identifier."""
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue
        return Reaction.model_validate(
            {
                **term["reaction"],
                "label": term.get("label", ""),
            }
        )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12817",
        "RHEA:13513",
        "RHEA:18093",
        "RHEA:29603",
        "RHEA:53352",
    ],
)
def test_chch_parent_accepts_unsaturation_or_hydrogenation_state_change(
    rhea_id: str,
) -> None:
    """Accept visible C-C desaturation, including aromatic and generic labels."""
    reaction = _load_rhea_reaction(rhea_id)
    result = OxidoreductaseActingOnTheCHCHGroupOfDonors().check_membership(reaction)
    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10692",
        "RHEA:12384",
        "RHEA:13489",
        "RHEA:18257",
        "RHEA:19901",
        "RHEA:20617",
        "RHEA:20980",
        "RHEA:25576",
    ],
)
def test_chch_parent_accepts_oxygen_acceptor_child(
    rhea_id: str,
) -> None:
    """Aggregate O2/H2O2 CH-CH donor oxidations through the oxygen child."""
    reaction = _load_rhea_reaction(rhea_id)
    result = OxidoreductaseActingOnTheCHCHGroupOfDonors().check_membership(reaction)
    assert result.is_member is True
    assert "oxygen acceptor child" in result.explanation


def test_chch_parent_accepts_fumarate_succinate_acceptor_pair() -> None:
    """Accept dihydroorotate oxidation with fumarate reduced to succinate."""
    reaction = _load_rhea_reaction("RHEA:30059")
    result = OxidoreductaseActingOnTheCHCHGroupOfDonors().check_membership(reaction)
    assert result.is_member is True
    assert "fumarate/succinate acceptor pair" in result.explanation


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10584",
        "RHEA:10620",
        "RHEA:11800",
        "RHEA:14469",
        "RHEA:16177",
        "RHEA:14773",
    ],
)
def test_chch_parent_rejects_adjacent_redox_neighbors(rhea_id: str) -> None:
    """Reject adjacent reactions without a direct CH-CH redox pair."""
    reaction = _load_rhea_reaction(rhea_id)
    result = OxidoreductaseActingOnTheCHCHGroupOfDonors().check_membership(reaction)
    assert result.is_member is False
