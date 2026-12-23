"""Focused tests for exact child isomerase delegation."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.isomerase import Isomerase
from autarch.ontology.other_isomerase import OtherIsomerase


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


@pytest.mark.parametrize("classifier_cls", [Isomerase, OtherIsomerase])
@pytest.mark.parametrize(
    ("rhea_id", "explanation_marker"),
    [
        ("RHEA:10660", "RacemaseAndEpimeraseActingOnAminoAcidsAndDerivatives"),
        ("RHEA:20201", "RacemaseAndEpimeraseActingOnAminoAcidsAndDerivatives"),
        ("RHEA:22376", "PseudouridineSynthaseActivity"),
    ],
)
def test_isomerase_parents_accept_exact_child_contexts(
    classifier_cls: type[Isomerase],
    rhea_id: str,
    explanation_marker: str,
) -> None:
    """Promote exact isomerase child matches into parent isomerase classes."""
    reaction = _load_rhea_reaction(rhea_id)

    result = classifier_cls().check_membership(reaction)

    assert result.is_member is True
    assert explanation_marker in result.explanation


@pytest.mark.parametrize("classifier_cls", [Isomerase, OtherIsomerase])
@pytest.mark.parametrize("rhea_id", ["RHEA:27489", "RHEA:31035"])
def test_isomerase_child_delegation_keeps_boundary_residuals_out(
    classifier_cls: type[Isomerase],
    rhea_id: str,
) -> None:
    """Do not widen parent isomerase rules for unresolved residual patterns."""
    reaction = _load_rhea_reaction(rhea_id)

    assert classifier_cls().check_membership(reaction).is_member is False
