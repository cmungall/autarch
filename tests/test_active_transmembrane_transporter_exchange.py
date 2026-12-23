"""Focused tests for active transporter exchange contexts."""

from __future__ import annotations

import json
from pathlib import Path

from autarch.datamodel import Reaction
from autarch.ontology.active_transmembrane_transporter_activity import (
    ActiveTransmembraneTransporterActivity,
)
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


def test_active_transporter_accepts_atp_adp_exchange() -> None:
    """Accept ATP/ADP transmembrane exchange as active transport."""
    reaction = _load_rhea_reaction("RHEA:34999")
    result = ActiveTransmembraneTransporterActivity().check_membership(reaction)
    assert result.is_member is True
    assert "ATP/ADP exchange" in result.explanation


def test_secondary_active_transport_rejects_atp_adp_exchange() -> None:
    """Keep ATP/ADP exchange out of secondary active transport."""
    reaction = _load_rhea_reaction("RHEA:34999")
    assert (
        SecondaryActiveTransmembraneTransporterActivity()
        .check_membership(reaction)
        .is_member
        is False
    )
