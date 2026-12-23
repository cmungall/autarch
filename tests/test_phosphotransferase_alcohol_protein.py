"""Protein-bound alcohol acceptor tests for EC 2.7.1 phosphotransferases."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.phosphotransferase_alcohol_group_as_acceptor import (
    PhosphotransferaseAlcoholGroupAsAcceptor,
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
        "RHEA:10216",
        "RHEA:10596",
        "RHEA:12008",
        "RHEA:19429",
        "RHEA:53904",
    ],
)
def test_alcohol_phosphotransferase_accepts_protein_alcohol_phosphorylation(
    rhea_id: str,
) -> None:
    """Accept generic phosphoprotein plus Ser/Thr/Tyr protein phosphorylation."""
    reaction = _load_rhea_reaction(rhea_id)
    result = PhosphotransferaseAlcoholGroupAsAcceptor().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:11860", "RHEA:22720", "RHEA:43384"])
def test_alcohol_phosphotransferase_rejects_protein_n_phosphorylation(
    rhea_id: str,
) -> None:
    """Histidine and arginine phosphoramidates are not alcohol acceptors."""
    reaction = _load_rhea_reaction(rhea_id)
    result = PhosphotransferaseAlcoholGroupAsAcceptor().check_membership(reaction)

    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:13613", "RHEA:13689", "RHEA:23764"])
def test_alcohol_phosphotransferase_accepts_diphosphate_donor_kinases(
    rhea_id: str,
) -> None:
    """PPi-dependent kinases transfer phosphate onto alcohol acceptors."""
    reaction = _load_rhea_reaction(rhea_id)
    result = PhosphotransferaseAlcoholGroupAsAcceptor().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:16397", "RHEA:16769", "RHEA:18381", "RHEA:20409", "RHEA:21288"],
)
def test_alcohol_phosphotransferase_accepts_organic_phosphodonors(
    rhea_id: str,
) -> None:
    """Organic phosphodonors can phosphorylate alcohol acceptors."""
    reaction = _load_rhea_reaction(rhea_id)
    result = PhosphotransferaseAlcoholGroupAsAcceptor().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:19933", "RHEA:19997"])
def test_alcohol_phosphotransferase_rejects_phosphodonor_hydrolysis(
    rhea_id: str,
) -> None:
    """Donor hydrolysis is not alcohol-group phosphotransferase chemistry."""
    reaction = _load_rhea_reaction(rhea_id)
    result = PhosphotransferaseAlcoholGroupAsAcceptor().check_membership(reaction)

    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:49236", "RHEA:49240", "RHEA:49296"])
def test_alcohol_phosphotransferase_accepts_phosphohistidine_pts_sugars(
    rhea_id: str,
) -> None:
    """PTS sugar imports transfer phosphate from phosphohistidine to an alcohol."""
    reaction = _load_rhea_reaction(rhea_id)
    result = PhosphotransferaseAlcoholGroupAsAcceptor().check_membership(reaction)

    assert result.is_member is True


def test_alcohol_phosphotransferase_rejects_phosphohistidine_hydrolysis() -> None:
    """Phosphohistidine hydrolysis is not alcohol-acceptor phosphotransfer."""
    reaction = _load_rhea_reaction("RHEA:47964")
    result = PhosphotransferaseAlcoholGroupAsAcceptor().check_membership(reaction)

    assert result.is_member is False
