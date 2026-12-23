"""Focused tests for secondary active transport coupling boundaries."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.secondary_active_transmembrane_transporter_activity import (
    SecondaryActiveTransmembraneTransporterActivity,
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
        "RHEA:28490",
        "RHEA:28835",
    ],
)
def test_secondary_active_transport_accepts_distinct_coupled_substrates(
    rhea_id: str,
) -> None:
    """Accept symport and antiport rows with two transported molecular identities."""
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        SecondaryActiveTransmembraneTransporterActivity()
        .check_membership(reaction)
        .is_member
        is True
    )


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11436",
        "RHEA:13973",
        "RHEA:30251",
    ],
)
def test_secondary_active_transport_rejects_hydron_only_energy_pumps(
    rhea_id: str,
) -> None:
    """Reject redox and diphosphate hydrolysis pumps with only hydron movement."""
    reaction = _load_rhea_reaction(rhea_id)
    result = SecondaryActiveTransmembraneTransporterActivity().check_membership(
        reaction
    )
    assert result.is_member is False
    assert "distinct coupled substrates" in result.explanation
