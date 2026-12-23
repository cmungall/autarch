"""Boundary tests for diphosphoric monoester hydrolase."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.diphosphoric_monoester_hydrolase import DiphosphoricMonoesterHydrolase


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue
        return Reaction.model_validate({**term["reaction"], "label": term.get("label", "")})
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


@pytest.mark.parametrize("rhea_id", ["RHEA:14253", "RHEA:33055"])
def test_diphosphoric_monoester_accepts_alarmone_diphosphoester_hydrolysis(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert DiphosphoricMonoesterHydrolase().check_membership(reaction).is_member is True


def test_diphosphoric_monoester_rejects_atp_chain_pyrophosphohydrolysis() -> None:
    reaction = _load_rhea_reaction("RHEA:22828")
    assert DiphosphoricMonoesterHydrolase().check_membership(reaction).is_member is False
