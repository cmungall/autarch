"""Focused tests for acyl-CoA desaturase carrier specificity."""

from __future__ import annotations

import json
from pathlib import Path

from autarch.datamodel import Reaction
from autarch.ontology.acyl_coa_desaturase_activity import AcylCoADesaturaseActivity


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


def test_acyl_coa_desaturase_rejects_acyl_acp_desaturase() -> None:
    """Acyl-[ACP] oxygen desaturation is not an acyl-CoA desaturase row."""
    reaction = _load_rhea_reaction("RHEA:11776")

    result = AcylCoADesaturaseActivity().check_membership(reaction)

    assert result.is_member is False

