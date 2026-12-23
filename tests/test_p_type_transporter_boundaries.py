"""Boundary tests for P-type ATPase transporter wrappers."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.p_type_ion_transporter_activity import PTypeIonTransporterActivity
from autarch.ontology.p_type_transmembrane_transporter_activity import (
    PTypeTransmembraneTransporterActivity,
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
        "RHEA:10260",
        "RHEA:10376",
        "RHEA:12132",
        "RHEA:14633",
        "RHEA:14733",
        "RHEA:16777",
        "RHEA:18105",
        "RHEA:18353",
        "RHEA:20621",
        "RHEA:20852",
        "RHEA:22044",
        "RHEA:25792",
        "RHEA:32779",
    ],
)
def test_p_type_wrappers_accept_supported_p_type_cation_directions(
    rhea_id: str,
) -> None:
    """Accept cached P-type ATPase ion/direction contexts."""
    reaction = _load_rhea_reaction(rhea_id)

    assert PTypeIonTransporterActivity().check_membership(reaction).is_member is True
    assert (
        PTypeTransmembraneTransporterActivity().check_membership(reaction).is_member
        is True
    )


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:12332", "RHEA:15557", "RHEA:17365", "RHEA:29795"],
)
def test_p_type_wrappers_reject_adjacent_atpase_cation_transporters(
    rhea_id: str,
) -> None:
    """Reject ATPase-coupled cation transport without a P-type direction context."""
    reaction = _load_rhea_reaction(rhea_id)

    p_type_ion = PTypeIonTransporterActivity().check_membership(reaction)
    p_type_transmembrane = PTypeTransmembraneTransporterActivity().check_membership(
        reaction
    )

    assert p_type_ion.is_member is False
    assert p_type_transmembrane.is_member is False
    assert "p-type ion/direction" in p_type_ion.explanation.lower()
    assert "p-type ion/direction" in p_type_transmembrane.explanation.lower()
