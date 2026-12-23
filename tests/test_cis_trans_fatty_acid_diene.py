"""Focused tests for free fatty-acid cis/trans diene isomerization."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.cis_trans_isomerase import CisTransIsomerase
from autarch.ontology.cis_trans_isomerases import CisTransIsomerases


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


def test_cis_trans_isomerase_accepts_free_fatty_acid_diene_migration() -> None:
    """Accept octadecadienoate E/Z isomerization with double-bond migration."""
    reaction = _load_rhea_reaction("RHEA:17381")

    assert CisTransIsomerases().check_membership(reaction).is_member is True
    assert CisTransIsomerase().check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:14889", "RHEA:23716"])
def test_cis_trans_isomerase_rejects_acyl_coa_double_bond_migration(
    rhea_id: str,
) -> None:
    """Keep CoA/ACP and broader polyene isomerases out of this branch."""
    reaction = _load_rhea_reaction(rhea_id)

    assert CisTransIsomerase().check_membership(reaction).is_member is False
