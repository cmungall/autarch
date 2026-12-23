"""Focused tests for residual C-acyltransferase contexts."""

from __future__ import annotations

import json
from pathlib import Path

from autarch.datamodel import Reaction
from autarch.ontology.c_acyltransferase_activity import CAcyltransferaseActivity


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


def test_c_acyltransferase_accepts_serine_fatty_acyl_coa_condensation() -> None:
    """Accept serine palmitoyltransferase-like C-acyl condensation."""
    reaction = _load_rhea_reaction("RHEA:14761")

    result = CAcyltransferaseActivity().check_membership(reaction)

    assert result.is_member is True
