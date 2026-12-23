"""acyl-CoA dehydrogenase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.lipid_utils import double_bond_count, is_fatty_acyl_coa_like
from autarch.ontology.oxidoreductase_acting_on_the_ch_ch_group_of_donors_with_a_flavin_as_acceptor import (
    OxidoreductaseActingOnTheCHCHGroupOfDonorsWithAFlavinAsAcceptor,
)


class AcylCoADehydrogenaseActivity(
    OxidoreductaseActingOnTheCHCHGroupOfDonorsWithAFlavinAsAcceptor
):
    """acyl-CoA dehydrogenase activity."""

    GO_ID = "GO:0003995"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        parent = super().check_membership_impl(reaction)
        if not parent.is_member:
            return parent

        if self._has_matching_pair(
            reaction.left_participants, reaction.right_participants
        ) or self._has_matching_pair(
            reaction.right_participants, reaction.left_participants
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Acyl-CoA dehydrogenase activity: flavin/ETF-dependent dehydrogenation of an acyl-CoA substrate",
            )
        return ClassificationResult(
            is_member=False,
            explanation="No acyl-CoA substrate/product pair with the expected dehydrogenation pattern detected",
        )

    @staticmethod
    def _has_matching_pair(
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        left_coa = [
            participant
            for participant in left_participants
            if AcylCoADehydrogenaseActivity._is_fatty_acyl_coa_dehydrogenase_participant(
                participant
            )
        ]
        right_coa = [
            participant
            for participant in right_participants
            if AcylCoADehydrogenaseActivity._is_fatty_acyl_coa_dehydrogenase_participant(
                participant
            )
        ]
        for substrate in left_coa:
            for product in right_coa:
                if double_bond_count(product) == double_bond_count(substrate) + 1:
                    return True
        return False

    @staticmethod
    def _is_fatty_acyl_coa_dehydrogenase_participant(participant: Participant) -> bool:
        """Return True for non-aromatic fatty acyl-CoA dehydrogenase substrates."""
        if not is_fatty_acyl_coa_like(participant):
            return False
        mol = participant.get_mol()
        if mol is None:
            return True
        aromatic_carbons = sum(
            1
            for atom in mol.GetAtoms()
            if atom.GetIsAromatic() and atom.GetAtomicNum() == 6
        )
        return aromatic_carbons <= 5
