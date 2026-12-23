"""Focused tests for the CH-OH oxidoreductase parent boundary."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.oxidoreductase_acting_on_ch_oh_group_of_donors import (
    OxidoreductaseActingOnCHOHGroupOfDonors,
)
from autarch.ontology.oxidoreductase_acting_on_the_ch_oh_group_of_donors_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor,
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
        "RHEA:10044",
        "RHEA:10052",
        "RHEA:10392",
    ],
)
def test_choh_parent_accepts_visible_alcohol_carbonyl_interconversion(
    rhea_id: str,
) -> None:
    """Accept NAD(P)-linked alcohol to carbonyl interconversion."""
    reaction = _load_rhea_reaction(rhea_id)
    result = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10036",
        "RHEA:10552",
        "RHEA:18513",
        "RHEA:22308",
    ],
)
def test_choh_parent_accepts_oxygen_acceptor_child(
    rhea_id: str,
) -> None:
    """Accept EC 1.1.3 oxygen-as-acceptor chemistry through the parent."""
    reaction = _load_rhea_reaction(rhea_id)
    result = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    assert result.is_member is True


def test_choh_parent_accepts_lactate_malate_transhydrogenase() -> None:
    """Accept direct lactate/oxaloacetate to pyruvate/malate redox."""
    reaction = _load_rhea_reaction("RHEA:10984")

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:13521", "RHEA:16465", "RHEA:19909"])
def test_choh_parent_accepts_cytochrome_lactate_dehydrogenases(
    rhea_id: str,
) -> None:
    """Accept lactate-to-pyruvate redox with cytochrome iron acceptors."""
    reaction = _load_rhea_reaction(rhea_id)

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is False


def test_choh_parent_accepts_cytochrome_polyol_dehydrogenase() -> None:
    """Accept sugar alcohol to cyclic sugar redox with cytochrome iron."""
    reaction = _load_rhea_reaction("RHEA:17597")

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12548",
        "RHEA:19401",
        "RHEA:25229",
        "RHEA:27445",
        "RHEA:48488",
        "RHEA:55668",
    ],
)
def test_choh_parent_accepts_supported_alcohol_dehydrogenase_child_contexts(
    rhea_id: str,
) -> None:
    """Accept curated alcohol dehydrogenase contexts through the EC 1.1 parent."""
    reaction = _load_rhea_reaction(rhea_id)

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12084",
        "RHEA:14925",
        "RHEA:15029",
        "RHEA:16765",
        "RHEA:19661",
        "RHEA:19837",
    ],
)
def test_choh_parent_accepts_polyol_to_cyclic_sugar_dehydrogenases(
    rhea_id: str,
) -> None:
    """Accept NAD(P)-linked sugar alcohol oxidations hidden by cyclic products."""
    reaction = _load_rhea_reaction(rhea_id)

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12396",
        "RHEA:13325",
        "RHEA:21728",
        "RHEA:23596",
        "RHEA:25780",
    ],
)
def test_choh_parent_accepts_nucleotide_sugar_uronate_dehydrogenases(
    rhea_id: str,
) -> None:
    """Accept nucleotide-sugar primary alcohol oxidation to uronates."""
    reaction = _load_rhea_reaction(rhea_id)

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


def test_choh_parent_accepts_nucleotide_heterocycle_oxidation() -> None:
    """Accept water-coupled nucleotide heterocycle oxidation."""
    reaction = _load_rhea_reaction("RHEA:11708")

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:11676", "RHEA:23144"])
def test_choh_parent_accepts_cyclic_sugar_aldonate_dehydrogenases(
    rhea_id: str,
) -> None:
    """Accept cyclic sugar oxidation to an aldonic acid product."""
    reaction = _load_rhea_reaction(rhea_id)

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


def test_choh_parent_accepts_aldose_to_aldonolactone_dehydrogenase() -> None:
    """Accept acyclic aldose oxidation to a cyclic aldonolactone."""
    reaction = _load_rhea_reaction("RHEA:15789")

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


def test_choh_parent_accepts_glucose_fructose_transhydrogenase() -> None:
    """Accept sugar-sugar redox to gluconolactone and sorbitol."""
    reaction = _load_rhea_reaction("RHEA:20637")

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is False


def test_choh_parent_accepts_pyridoxal_lactone_dehydrogenase() -> None:
    """Accept pyridoxal oxidation to 4-pyridoxolactone."""
    reaction = _load_rhea_reaction("RHEA:21336")

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


def test_choh_parent_accepts_histidinol_dehydrogenase() -> None:
    """Accept two-step histidinol oxidation to histidine."""
    reaction = _load_rhea_reaction("RHEA:20641")

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


def test_choh_parent_accepts_ribitylamino_uracil_dehydrogenase() -> None:
    """Accept ribitylamino-uracil oxidation to a cyclic ribosyl product."""
    reaction = _load_rhea_reaction("RHEA:17845")

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:35691", "RHEA:35695", "RHEA:35699"])
def test_choh_parent_accepts_cyclic_hemiacetal_forming_dehydrogenases(
    rhea_id: str,
) -> None:
    """Accept NAD(P)-linked redox forming a cyclic hemiacetal product."""
    reaction = _load_rhea_reaction(rhea_id)

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


def test_choh_parent_accepts_aromatizing_polyphenol_dehydrogenase() -> None:
    """Accept NAD(P)-linked aromatization to a polyphenol product."""
    reaction = _load_rhea_reaction("RHEA:21908")

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


def test_choh_parent_accepts_cyclic_hemiacetal_to_pyranone_dehydrogenase() -> None:
    """Accept NAD(P)-linked cyclic hemiacetal oxidation to a pyranone."""
    reaction = _load_rhea_reaction("RHEA:29587")

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:19981", "RHEA:19985"])
def test_choh_parent_accepts_hydroxymethyl_glutathione_dehydrogenases(
    rhea_id: str,
) -> None:
    """Accept S-hydroxymethyl glutathione oxidation to S-formylglutathione."""
    reaction = _load_rhea_reaction(rhea_id)

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10992",
        "RHEA:13357",
        "RHEA:14225",
        "RHEA:14909",
        "RHEA:15109",
        "RHEA:15505",
        "RHEA:15761",
        "RHEA:17681",
        "RHEA:18229",
        "RHEA:18841",
        "RHEA:18845",
        "RHEA:20880",
        "RHEA:21596",
        "RHEA:23000",
        "RHEA:23948",
        "RHEA:26345",
        "RHEA:26438",
    ],
)
def test_choh_parent_accepts_hydroxyacid_to_oxoacid_dehydrogenases(
    rhea_id: str,
) -> None:
    """Retained carboxylates should not mask CH-OH to carbonyl oxidation."""
    reaction = _load_rhea_reaction(rhea_id)

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11168",
        "RHEA:13281",
        "RHEA:16197",
        "RHEA:17397",
        "RHEA:19913",
        "RHEA:22256",
        "RHEA:22432",
        "RHEA:32711",
    ],
)
def test_choh_parent_accepts_beta_hydroxyacyl_thioester_dehydrogenases(
    rhea_id: str,
) -> None:
    """Accept NAD(P)-linked beta-hydroxyacyl thioester to beta-keto thioester redox."""
    reaction = _load_rhea_reaction(rhea_id)

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:14833", "RHEA:15989"])
def test_choh_parent_accepts_mevalonate_hmg_coa_dehydrogenases(
    rhea_id: str,
) -> None:
    """Accept two-NAD(P) mevalonate oxidation to HMG-CoA."""
    reaction = _load_rhea_reaction(rhea_id)

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is True
    assert nad_branch.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:11804", "RHEA:15681"])
def test_choh_parent_still_rejects_net_aldehyde_to_carboxylate_redox(
    rhea_id: str,
) -> None:
    """Keep EC 1.2 aldehyde/carboxylate conversions out of the CH-OH parent."""
    reaction = _load_rhea_reaction(rhea_id)

    parent = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    nad_branch = OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert parent.is_member is False
    assert nad_branch.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:18265", "RHEA:32367"])
def test_choh_parent_rejects_nearby_non_choh_boundary_cases(
    rhea_id: str,
) -> None:
    """Keep nearby cyclic/acyl or CH-CH redox boundary cases out of the parent."""
    reaction = _load_rhea_reaction(rhea_id)
    result = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    assert result.is_member is False


def test_choh_parent_rejects_mycothiol_formaldehyde_aldehyde_oxo_boundary() -> None:
    """Keep the mycothiol formaldehyde dehydrogenase in the EC 1.2 branch."""
    reaction = _load_rhea_reaction("RHEA:28502")
    result = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11800",
        "RHEA:12000",
        "RHEA:12260",
        "RHEA:13841",
        "RHEA:13949",
    ],
)
def test_choh_parent_rejects_nad_reactions_without_choh_redox_evidence(
    rhea_id: str,
) -> None:
    """Reject NAD(P) reactions that lack CH-OH to carbonyl evidence."""
    reaction = _load_rhea_reaction(rhea_id)
    result = OxidoreductaseActingOnCHOHGroupOfDonors().check_membership(reaction)
    assert result.is_member is False
