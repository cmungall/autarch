"""Triphosphoribosyl-transfer tests for substituted-phosphate transfer."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.phosphotransferase_for_other_substituted_phosphate_groups import (
    PhosphotransferaseForOtherSubstitutedPhosphateGroups,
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


@pytest.mark.parametrize("rhea_id", ["RHEA:15117", "RHEA:34679"])
def test_substituted_phosphate_accepts_atp_adenine_triphosphoribosyl_transfer(
    rhea_id: str,
) -> None:
    """Accept ATP donors that release adenine and transfer triphosphoribose."""
    reaction = _load_rhea_reaction(rhea_id)
    result = PhosphotransferaseForOtherSubstitutedPhosphateGroups().check_membership(
        reaction
    )

    assert result.is_member is True


def test_substituted_phosphate_keeps_phosphonate_decarboxylation_out() -> None:
    """The phosphonate decarboxylase residual has no substituted-phosphate leaving group."""
    reaction = _load_rhea_reaction("RHEA:14045")
    result = PhosphotransferaseForOtherSubstitutedPhosphateGroups().check_membership(
        reaction
    )

    assert result.is_member is False
