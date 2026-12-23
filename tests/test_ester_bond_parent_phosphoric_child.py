"""Focused tests for ester-bond parent phosphoric-ester delegation."""

from __future__ import annotations

import json
from pathlib import Path

from autarch.datamodel import Reaction
from autarch.ontology.hydrolase_acting_on_ester_bonds import (
    HydrolaseActingOnEsterBonds,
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


def test_ester_bond_parent_accepts_nucleoside_triphosphoester_hydrolysis() -> None:
    """Delegate dGTP triphosphoester hydrolysis through PhosphoricEsterHydrolase."""
    reaction = _load_rhea_reaction("RHEA:15193")
    result = HydrolaseActingOnEsterBonds().check_membership(reaction)

    assert result.is_member is True
