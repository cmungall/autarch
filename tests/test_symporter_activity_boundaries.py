"""Focused boundaries for symporter orientation and coupling."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.solute_monoatomic_cation_symporter_activity import (
    SoluteMonoatomicCationSymporterActivity,
)
from autarch.ontology.solute_proton_symporter_activity import (
    SoluteProtonSymporterActivity,
)
from autarch.ontology.symporter_activity import SymporterActivity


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
        "RHEA:28490",
        "RHEA:28967",
    ],
)
def test_symporter_accepts_label_aligned_coupled_transport(rhea_id: str) -> None:
    """Accept rows whose label locations show coupled same-direction movement."""
    reaction = _load_rhea_reaction(rhea_id)
    result = SymporterActivity().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:28835",
        "RHEA:28839",
        "RHEA:29251",
        "RHEA:29467",
        "RHEA:33139",
    ],
)
def test_symporter_rejects_label_opposed_exchange_rows(rhea_id: str) -> None:
    """Reject antiport/exchange rows even when cached participant locations align."""
    reaction = _load_rhea_reaction(rhea_id)
    result = SymporterActivity().check_membership(reaction)

    assert result.is_member is False
    assert "not aligned" in result.explanation


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11436",
        "RHEA:13973",
        "RHEA:20852",
        "RHEA:30251",
    ],
)
def test_symporter_rejects_hydron_only_energy_pumps(rhea_id: str) -> None:
    """Reject stoichiometric hydron-only movement as not coupled symport."""
    reaction = _load_rhea_reaction(rhea_id)
    result = SymporterActivity().check_membership(reaction)

    assert result.is_member is False
    assert "distinct transported substrates" in result.explanation


@pytest.mark.parametrize("rhea_id", ["RHEA:28839", "RHEA:29251", "RHEA:29467"])
def test_solute_proton_symporter_rejects_label_opposed_antiport(rhea_id: str) -> None:
    """Reject proton antiport rows previously hidden by normalized cache locations."""
    reaction = _load_rhea_reaction(rhea_id)
    result = SoluteProtonSymporterActivity().check_membership(reaction)

    assert result.is_member is False


def test_solute_monoatomic_cation_symporter_accepts_cation_cation_symport() -> None:
    """Accept K(+)/H(+) symport once label orientation disambiguates antiport."""
    reaction = _load_rhea_reaction("RHEA:28490")
    result = SoluteMonoatomicCationSymporterActivity().check_membership(reaction)

    assert result.is_member is True
