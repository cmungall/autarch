"""Focused carboxy-lyase residual tests."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.carboxy_lyase import CarboxyLyase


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


@pytest.mark.parametrize("rhea_id", ["RHEA:10524", "RHEA:16509", "RHEA:18781"])
def test_carboxy_lyase_accepts_direct_organic_decarboxylation(
    rhea_id: str,
) -> None:
    """Accept direct organic carboxyl loss to one product plus CO2."""
    reaction = _load_rhea_reaction(rhea_id)
    result = CarboxyLyase().check_membership(reaction)

    assert result.is_member is True


def test_carboxy_lyase_accepts_glyoxylate_carboligase() -> None:
    """Accept two-glyoxylate condensation with CO2 release."""
    reaction = _load_rhea_reaction("RHEA:10136")
    result = CarboxyLyase().check_membership(reaction)

    assert result.is_member is True


def test_carboxy_lyase_accepts_phosphate_assisted_bicarbonate_release() -> None:
    """Accept oxaloacetate decarboxylation that releases hydrogencarbonate."""
    reaction = _load_rhea_reaction("RHEA:28370")
    result = CarboxyLyase().check_membership(reaction)

    assert result.is_member is True


def test_carboxy_lyase_accepts_acetylenedicarboxylate_hydrating_decarboxylation() -> (
    None
):
    """Accept acetylenedicarboxylate hydration/decarboxylation to pyruvate."""
    reaction = _load_rhea_reaction("RHEA:17733")
    result = CarboxyLyase().check_membership(reaction)

    assert result.is_member is True


def test_carboxy_lyase_accepts_hydrolytic_cyclic_anhydride_decarboxylation() -> None:
    """Accept water-assisted cyclic anhydride opening with CO2 release."""
    reaction = _load_rhea_reaction("RHEA:13885")
    result = CarboxyLyase().check_membership(reaction)

    assert result.is_member is True


def test_carboxy_lyase_accepts_indole_phosphate_cyclodehydrating_decarboxylation() -> (
    None
):
    """Accept anthranilate/ribulose phosphate cyclodehydration with CO2 release."""
    reaction = _load_rhea_reaction("RHEA:23476")
    result = CarboxyLyase().check_membership(reaction)

    assert result.is_member is True


def test_carboxy_lyase_accepts_rubisco_reverse_decarboxylation() -> None:
    """Accept RuBisCO reverse direction as parent carboxy-lyase chemistry."""
    reaction = _load_rhea_reaction("RHEA:23124")
    result = CarboxyLyase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:11120", "RHEA:13389", "RHEA:23972"])
def test_carboxy_lyase_rejects_adjacent_co2_releasing_contexts(
    rhea_id: str,
) -> None:
    """Reject inorganic, redox-coupled, and transport-coupled CO2 release."""
    reaction = _load_rhea_reaction(rhea_id)
    result = CarboxyLyase().check_membership(reaction)

    assert result.is_member is False


def test_carboxy_lyase_rejects_bicarbonate_carboxylation_ligase() -> None:
    """Reject ATP-dependent bicarbonate incorporation rather than release."""
    reaction = _load_rhea_reaction("RHEA:11308")
    result = CarboxyLyase().check_membership(reaction)

    assert result.is_member is False
