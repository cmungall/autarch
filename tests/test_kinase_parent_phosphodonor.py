"""Focused tests for broad kinase parent phosphodonor coverage."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.kinase import Kinase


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
        "RHEA:11024",
        "RHEA:11364",
        "RHEA:11460",
        "RHEA:13689",
        "RHEA:15953",
        "RHEA:18737",
        "RHEA:20105",
        "RHEA:23764",
        "RHEA:24276",
        "RHEA:11668",
        "RHEA:10256",
        "RHEA:16397",
        "RHEA:16769",
        "RHEA:18381",
        "RHEA:20409",
        "RHEA:21288",
    ],
)
def test_kinase_accepts_recognized_noncanonical_phosphodonor_transfers(
    rhea_id: str,
) -> None:
    """Accept one-substrate kinase transfers from ADP, ATP-to-AMP, or diphosphate."""
    reaction = _load_rhea_reaction(rhea_id)
    assert Kinase().check_membership(reaction).is_member is True


def test_kinase_rejects_carbamoyl_phosphate_synthetase_branch() -> None:
    """Reject ATP-dependent carbamoyl phosphate formation as multi-substrate chemistry."""
    reaction = _load_rhea_reaction("RHEA:10152")
    assert Kinase().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:19933", "RHEA:19997"])
def test_kinase_rejects_organic_phosphodonor_hydrolysis(rhea_id: str) -> None:
    """Reject donor hydrolysis when no acceptor gains the phosphate."""
    reaction = _load_rhea_reaction(rhea_id)
    assert Kinase().check_membership(reaction).is_member is False
