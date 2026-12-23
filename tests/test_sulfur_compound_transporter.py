"""Tests for sulfur-compound transporter substrate handling."""

from autarch.datamodel import Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.sulfur_compound_transmembrane_transporter_activity import (
    SulfurCompoundTransmembraneTransporterActivity,
)
from autarch.ontology.transport_utils import (
    CHEBI_GENERIC_ACYL_COA_CARRIER,
    CHEBI_GENERIC_GLUTATHIONE_CARRIER,
    CHEBI_GENERIC_QUATERNARY_AMMONIUM_CARRIER,
)


def test_accepts_generic_acyl_coa_transport() -> None:
    reaction = _atp_coupled_transport(
        left=Participant(
            chebi_id=CHEBI_GENERIC_ACYL_COA_CARRIER,
            smiles="[1*]C(=O)SCC",
            location="out",
            name="an acyl-CoA",
        ),
        right=Participant(
            chebi_id=CHEBI_GENERIC_ACYL_COA_CARRIER,
            smiles="[1*]C(=O)SCC",
            location="in",
            name="an acyl-CoA",
        ),
    )

    result = SulfurCompoundTransmembraneTransporterActivity().check_membership_impl(
        reaction
    )

    assert result.is_member is True


def test_accepts_generic_s_substituted_glutathione_transport() -> None:
    reaction = _atp_coupled_transport(
        left=Participant(
            chebi_id=CHEBI_GENERIC_GLUTATHIONE_CARRIER,
            smiles="*SCC(N)C(=O)O",
            location="in",
            name="an S-substituted glutathione",
        ),
        right=Participant(
            chebi_id=CHEBI_GENERIC_GLUTATHIONE_CARRIER,
            smiles="*SCC(N)C(=O)O",
            location="out",
            name="an S-substituted glutathione",
        ),
    )

    result = SulfurCompoundTransmembraneTransporterActivity().check_membership_impl(
        reaction
    )

    assert result.is_member is True


def test_rejects_generic_non_sulfur_carrier_transport() -> None:
    reaction = _atp_coupled_transport(
        left=Participant(
            chebi_id=CHEBI_GENERIC_QUATERNARY_AMMONIUM_CARRIER,
            smiles="C[N+](C)(C)C",
            location="out",
            name="a quaternary ammonium",
        ),
        right=Participant(
            chebi_id=CHEBI_GENERIC_QUATERNARY_AMMONIUM_CARRIER,
            smiles="C[N+](C)(C)C",
            location="in",
            name="a quaternary ammonium",
        ),
    )

    result = SulfurCompoundTransmembraneTransporterActivity().check_membership_impl(
        reaction
    )

    assert result.is_member is False


def _atp_coupled_transport(left: Participant, right: Participant) -> Reaction:
    return Reaction(
        left_participants=[
            left,
            Participant(chebi_id=CHEBI_ATP),
            Participant(chebi_id=CHEBI_H2O),
        ],
        right_participants=[
            right,
            Participant(chebi_id=CHEBI_ADP),
            Participant(chebi_id=CHEBI_PHOSPHATE),
            Participant(chebi_id=CHEBI_H_PLUS),
        ],
    )
