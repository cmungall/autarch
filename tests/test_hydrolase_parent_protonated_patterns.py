"""Focused tests for broad Hydrolase proton balance and lyase boundaries."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.hydrolase import Hydrolase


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
        "RHEA:10148",
        "RHEA:10412",
        "RHEA:11232",
        "RHEA:16069",
    ],
)
def test_hydrolase_accepts_proton_balanced_hydrolysis(rhea_id: str) -> None:
    """Accept ordinary hydrolyses with explicit hydron on either side."""
    reaction = _load_rhea_reaction(rhea_id)

    assert Hydrolase().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:16933",
        "RHEA:20996",
        "RHEA:32963",
    ],
)
def test_hydrolase_keeps_keto_ammonium_hydrolase_rows(rhea_id: str) -> None:
    """Keep true hydrolases that release ammonium without a lyase leaving group."""
    reaction = _load_rhea_reaction(rhea_id)

    assert Hydrolase().check_membership(reaction).is_member is True


def test_hydrolase_keeps_prenyl_diphosphate_hydrolase_boundary() -> None:
    """Keep the prenyl diphosphate hydrolase row despite terpene-synthase neighbors."""
    reaction = _load_rhea_reaction("RHEA:32075")

    assert Hydrolase().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11268",
        "RHEA:14005",
        "RHEA:16453",
        "RHEA:17733",
        "RHEA:19553",
        "RHEA:21704",
        "RHEA:23800",
        "RHEA:24927",
        "RHEA:27389",
        "RHEA:31151",
    ],
)
def test_hydrolase_rejects_lyase_like_water_reactions(rhea_id: str) -> None:
    """Reject water-consuming lyase/decarboxylation rows that mimic hydrolysis."""
    reaction = _load_rhea_reaction(rhea_id)

    assert Hydrolase().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:13973", "RHEA:20852"])
def test_hydrolase_rejects_transport_coupled_hydrolysis(rhea_id: str) -> None:
    """Reject transport rows even when ATP or diphosphate hydrolysis is visible."""
    reaction = _load_rhea_reaction(rhea_id)

    assert Hydrolase().check_membership(reaction).is_member is False
