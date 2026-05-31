"""Fallback boundary tests for the broad phosphorus-transfer parent."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.transferase_transferring_phosphorus_containing_groups import (
    TransferaseTransferringPhosphorusContainingGroups,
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
        "RHEA:11412",
        "RHEA:11576",
        "RHEA:15609",
        "RHEA:22088",
    ],
)
def test_phosphorus_transfer_parent_accepts_generic_fallback_transfers(
    rhea_id: str,
) -> None:
    """Generic fallback positives still change a non-cofactor phosphorus count."""
    reaction = _load_rhea_reaction(rhea_id)

    result = TransferaseTransferringPhosphorusContainingGroups().check_membership(
        reaction
    )

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11528",
        "RHEA:13665",
        "RHEA:15753",
        "RHEA:21080",
        "RHEA:22120",
        "RHEA:29391",
        "RHEA:30523",
        "RHEA:31211",
        "RHEA:47032",
    ],
)
def test_phosphorus_transfer_parent_rejects_non_phosphorus_fallback_neighbors(
    rhea_id: str,
) -> None:
    """ATP byproducts alone are not enough without phosphorus transfer."""
    reaction = _load_rhea_reaction(rhea_id)

    result = TransferaseTransferringPhosphorusContainingGroups().check_membership(
        reaction
    )

    assert result.is_member is False
    assert "non-cofactor" in result.explanation


@pytest.mark.parametrize("rhea_id", ["RHEA:18617", "RHEA:22356"])
def test_phosphorus_transfer_parent_rejects_pepck_decarboxylases(
    rhea_id: str,
) -> None:
    """Oxaloacetate-to-PEP decarboxylations are lyase chemistry."""
    reaction = _load_rhea_reaction(rhea_id)

    result = TransferaseTransferringPhosphorusContainingGroups().check_membership(
        reaction
    )

    assert result.is_member is False
    assert "decarboxylation" in result.explanation
