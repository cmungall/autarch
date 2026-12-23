"""nucleotidyltransferase.

Catalysis of the transfer of a nucleotidyl group from one compound (donor) to
another (acceptor).
"""

from autarch.datamodel import ClassificationResult, Participant, PolymerType, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_CDP,
    CHEBI_CMP,
    CHEBI_CTP,
    CHEBI_DIPHOSPHATE,
    CHEBI_GDP,
    CHEBI_GMP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NH4,
    CHEBI_PHOSPHATE,
    CHEBI_UDP,
    CHEBI_UMP,
    CHEBI_UTP,
)
from autarch.ontology.reaction import ReactionClass

CHEBI_DTTP = "CHEBI:37568"
CHEBI_DTDP = "CHEBI:58369"
CHEBI_DTMP = "CHEBI:63528"
CHEBI_POLYPHOSPHATE = "CHEBI:16838"
CHEBI_ADENYLYL_SULFATE = "CHEBI:58243"
CHEBI_SULFATE = "CHEBI:16189"
CHEBI_ADENOSINE_PHOSPHORAMIDATE = "CHEBI:57890"
CHEBI_BICARBONATE = "CHEBI:17544"
NUCLEOTIDE_SELF_CONDENSATION_MARKERS = (
    "bis(5'-adenosyl)",
    "bis(5'-guanosyl)",
    "c-di-gmp",
    "c-di-amp",
    "cgamp",
    "triphosphoadenylyl",
)
RNA_3_PRIME_NUCLEOTIDYLATION_PRODUCTS = (
    "rna(n)-3'-adenine ribonucleotide",
    "rna(n)-3'-uridine ribonucleotide",
)
GENERIC_TRIPHOSPHATE_DONOR_MARKERS = (
    "ribonucleoside 5'-triphosphate",
    "2'-deoxyribonucleoside 5'-triphosphate",
)
GENERIC_DIPHOSPHATE_DONOR_MARKERS = (
    "ribonucleoside 5'-diphosphate",
    "2'-deoxyribonucleoside 5'-diphosphate",
)


class Nucleotidyltransferase(ReactionClass):
    """nucleotidyltransferase.

    Catalysis of the transfer of a nucleotidyl group from one compound (donor)
    to another (acceptor).
    """

    GO_ID = "GO:0016779"
    EC_NUMBER_PREFIX = "2.7.7.-"
    DONOR_IDS = {
        CHEBI_ATP,
        CHEBI_GTP,
        CHEBI_UTP,
        CHEBI_CTP,
        CHEBI_DTTP,
        CHEBI_ADP,
        CHEBI_GDP,
        CHEBI_UDP,
        CHEBI_CDP,
    }
    FREE_NUCLEOTIDE_IDS = DONOR_IDS | {
        CHEBI_AMP,
        CHEBI_CMP,
        CHEBI_GMP,
        CHEBI_UMP,
        CHEBI_DTMP,
        CHEBI_DTDP,
    }
    BYPRODUCT_IDS = {CHEBI_PHOSPHATE, CHEBI_DIPHOSPHATE, CHEBI_POLYPHOSPHATE}
    SPECTATOR_IDS = {CHEBI_H2O, CHEBI_H_PLUS}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for nucleotidyl transfer by mass-balanced donor/acceptor logic."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not nucleotidyl transfer",
            )

        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
            reaction.label or "",
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
            reaction.label or "",
        )
        if reverse.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse.explanation} (reverse reaction orientation)",
            )

        return forward

    def _check_direction(
        self,
        left: list[Participant],
        right: list[Participant],
        label: str = "",
    ) -> ClassificationResult:
        """Evaluate one transfer orientation."""
        if self._is_polymer_extension(left, right, label):
            return ClassificationResult(
                is_member=True,
                explanation="Nucleotidyltransferase: polymer growth by nucleotidyl transfer with phosphate byproduct release",
            )
        if self._is_nucleotide_self_condensation(left, right, label):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Nucleotidyltransferase: nucleoside triphosphate "
                    "self-condensation with phosphate leaving-group release"
                ),
            )
        if self._is_adenylyl_sulfate_transfer(left, right):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Nucleotidyltransferase: adenylyl transfer through "
                    "adenylyl-sulfate chemistry"
                ),
            )
        if self._is_nucleotide_sugar_exchange(left, right, label):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Nucleotidyltransferase: nucleotide-sugar exchange with "
                    "a sugar 1-phosphate acceptor"
                ),
            )
        if self._is_rna_3_prime_nucleotidylation(left, right):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Nucleotidyltransferase: RNA 3' nucleotidylation with "
                    "diphosphate release"
                ),
            )
        if self._is_noncanonical_triphosphoribosyl_coa_transfer(left, right):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Nucleotidyltransferase: noncanonical triphosphoribosyl-"
                    "dephospho-CoA donor transfer with diphosphate release"
                ),
            )
        if self._is_carbamoyladenylate_formation(left, right):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Nucleotidyltransferase: ATP-dependent carbamoyladenylate "
                    "formation with diphosphate release"
                ),
            )
        if self._is_atp_assisted_trna_his_guanylylation(left, right, label):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Nucleotidyltransferase: ATP-assisted GTP transfer to the "
                    "tRNA(His) 5' end"
                ),
            )

        donors = [
            participant
            for participant in left
            if participant.chebi_id in self.DONOR_IDS
        ]
        byproducts = [
            participant
            for participant in right
            if participant.chebi_id in self.BYPRODUCT_IDS
        ]
        if not donors:
            return ClassificationResult(
                is_member=False,
                explanation="No nucleoside phosphate donor found",
            )
        if not byproducts:
            return ClassificationResult(
                is_member=False,
                explanation="No phosphate or diphosphate leaving group found",
            )
        if any(participant.chebi_id == CHEBI_AMP for participant in right):
            return ClassificationResult(
                is_member=False,
                explanation="AMP release indicates an ATP-dependent ligase or activation step, not nucleotidyl transfer",
            )

        left_reactive = [
            participant
            for participant in left
            if participant.chebi_id not in self.DONOR_IDS | self.SPECTATOR_IDS
        ]
        right_reactive = [
            participant
            for participant in right
            if participant.chebi_id not in self.BYPRODUCT_IDS | self.SPECTATOR_IDS
        ]
        if not left_reactive or not right_reactive:
            return ClassificationResult(
                is_member=False,
                explanation="No substantive acceptor substrate or nucleotidylated product remains after removing donors and leaving groups",
            )

        for donor in donors:
            donor_carbons = self._carbon_count(donor)
            donor_phosphorus = self._phosphorus_count(donor)
            donor_nitrogen = self._nitrogen_count(donor)
            if donor_carbons == 0 or donor_phosphorus == 0 or donor_nitrogen == 0:
                continue

            for byproduct in byproducts:
                byproduct_phosphorus = self._phosphorus_count(byproduct)
                if byproduct_phosphorus == 0:
                    continue

                for acceptor in left_reactive:
                    if acceptor.is_polymer() or acceptor.get_mol() is None:
                        continue
                    acceptor_carbons = self._carbon_count(acceptor)
                    if acceptor_carbons == 0:
                        continue
                    acceptor_phosphorus = self._phosphorus_count(acceptor)
                    for product in right_reactive:
                        if product.is_polymer() or product.get_mol() is None:
                            continue
                        if product.chebi_id in self.FREE_NUCLEOTIDE_IDS:
                            continue
                        if (
                            self._carbon_count(product)
                            != donor_carbons + acceptor_carbons
                        ):
                            continue
                        if self._phosphorus_count(product) != (
                            donor_phosphorus
                            + acceptor_phosphorus
                            - byproduct_phosphorus
                        ):
                            continue
                        if self._nitrogen_count(product) < donor_nitrogen:
                            continue
                        return ClassificationResult(
                            is_member=True,
                            explanation="Nucleotidyltransferase: a nucleoside phosphate donor transfers a nucleotidyl group to an acceptor with phosphate leaving-group release",
                        )

        return ClassificationResult(
            is_member=False,
            explanation="No nucleotidyl-transfer mass-balance signature detected",
        )

    def _is_polymer_extension(
        self,
        left: list[Participant],
        right: list[Participant],
        label: str = "",
    ) -> bool:
        """Detect polymerase-like nucleotidyl transfer on polymer backbones."""
        left_polymers = [
            participant for participant in left if participant.is_polymer()
        ]
        right_polymers = [
            participant for participant in right if participant.is_polymer()
        ]
        left_signatures = {
            (participant.polymer_type, participant.polymer_index)
            for participant in left_polymers
        }
        right_signatures = {
            (participant.polymer_type, participant.polymer_index)
            for participant in right_polymers
        }
        if len(left_signatures) != 1 or len(right_signatures) != 1:
            return False

        left_polymer_type, left_polymer_index = next(iter(left_signatures))
        right_polymer_type, right_polymer_index = next(iter(right_signatures))
        if left_polymer_type != right_polymer_type:
            return False
        if left_polymer_type not in {
            PolymerType.RNA,
            PolymerType.DNA,
            PolymerType.TRNA,
            PolymerType.POLYNUCLEOTIDE,
        }:
            return False
        if left_polymer_index != "n" or right_polymer_index != "n+1":
            return False

        left_text = " ".join(
            self._participant_text(participant).lower() for participant in left
        )
        label_text = label.lower()
        has_donor = (
            any(
                self._is_nucleoside_triphosphate_donor(participant)
                for participant in left
            )
            or any(
                marker in label_text for marker in GENERIC_TRIPHOSPHATE_DONOR_MARKERS
            )
            or any(marker in left_text for marker in GENERIC_DIPHOSPHATE_DONOR_MARKERS)
        )
        has_byproduct = any(
            participant.chebi_id in self.BYPRODUCT_IDS for participant in right
        )
        return has_donor and has_byproduct

    def _is_nucleotide_self_condensation(
        self,
        left: list[Participant],
        right: list[Participant],
        label: str,
    ) -> bool:
        """Detect ATP/GTP-only condensation into di/oligonucleotide phosphates."""
        if self._has_water(left + right):
            return False

        left_ids = self._participant_ids(left)
        right_ids = self._participant_ids(right)
        if not left_ids & self.DONOR_IDS:
            return False
        if not right_ids & self.BYPRODUCT_IDS:
            return False

        left_core = [
            participant
            for participant in left
            if participant.chebi_id not in self.DONOR_IDS | {CHEBI_H_PLUS}
        ]
        if left_core:
            return False

        product_text = " ".join(
            [label, *(self._participant_text(participant) for participant in right)]
        ).lower()
        return any(
            marker in product_text for marker in NUCLEOTIDE_SELF_CONDENSATION_MARKERS
        )

    def _is_adenylyl_sulfate_transfer(
        self,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        """Detect sulfate adenylylation and adenylyl-sulfate amidation."""
        if self._has_water(left + right):
            return False

        left_ids = self._participant_ids(left)
        right_ids = self._participant_ids(right)
        if (
            CHEBI_SULFATE in left_ids
            and bool(left_ids & self.DONOR_IDS)
            and CHEBI_ADENYLYL_SULFATE in right_ids
            and bool(right_ids & self.BYPRODUCT_IDS)
        ):
            return True

        return {CHEBI_ADENYLYL_SULFATE, CHEBI_NH4} <= left_ids and {
            CHEBI_ADENOSINE_PHOSPHORAMIDATE,
            CHEBI_SULFATE,
        } <= right_ids

    def _is_nucleotide_sugar_exchange(
        self,
        left: list[Participant],
        right: list[Participant],
        label: str,
    ) -> bool:
        """Detect UDP-sugar plus sugar-1-phosphate exchange reactions."""
        if self._has_water(left + right):
            return False

        left_core = [p for p in left if p.chebi_id != CHEBI_H_PLUS]
        right_core = [p for p in right if p.chebi_id != CHEBI_H_PLUS]
        if len(left_core) != 2 or len(right_core) != 2:
            return False

        combined_text = " ".join(
            [
                label,
                *(
                    self._participant_text(participant)
                    for participant in left_core + right_core
                ),
            ]
        ).lower()
        return "udp-" in combined_text and "1-phosphate" in combined_text

    def _is_rna_3_prime_nucleotidylation(
        self,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        """Detect cached RNA 3' nucleotidylation products without polymer metadata."""
        if self._has_water(left + right):
            return False

        left_ids = self._participant_ids(left)
        right_ids = self._participant_ids(right)
        if not left_ids & self.DONOR_IDS or CHEBI_DIPHOSPHATE not in right_ids:
            return False

        has_rna_substrate = any(
            participant.polymer_type == PolymerType.RNA
            and participant.polymer_index == "n"
            for participant in left
        )
        has_nucleotidylated_rna_product = any(
            any(
                marker in self._participant_text(participant).lower()
                for marker in RNA_3_PRIME_NUCLEOTIDYLATION_PRODUCTS
            )
            for participant in right
        )
        return has_rna_substrate and has_nucleotidylated_rna_product

    def _is_noncanonical_triphosphoribosyl_coa_transfer(
        self,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        """Detect ACP installation from triphosphoribosyl-dephospho-CoA donors."""
        right_ids = self._participant_ids(right)
        if CHEBI_DIPHOSPHATE not in right_ids:
            return False

        left_text = " ".join(
            self._participant_text(participant) for participant in left
        ).lower()
        right_text = " ".join(
            self._participant_text(participant) for participant in right
        ).lower()
        return (
            "triphospho" in left_text
            and "ribosyl" in left_text
            and "dephospho-coa" in left_text
            and ("protein" in right_text or "holo" in right_text)
        )

    def _is_carbamoyladenylate_formation(
        self,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        """Detect ATP plus bicarbonate formation of aminoacyl carbamoyladenylates."""
        left_ids = self._participant_ids(left)
        right_ids = self._participant_ids(right)
        if {CHEBI_ATP, CHEBI_BICARBONATE} - left_ids:
            return False
        if {CHEBI_DIPHOSPHATE, CHEBI_H2O} - right_ids:
            return False

        right_text = " ".join(
            self._participant_text(participant) for participant in right
        ).lower()
        return "carbamoyladenylate" in right_text

    def _is_atp_assisted_trna_his_guanylylation(
        self,
        left: list[Participant],
        right: list[Participant],
        label: str,
    ) -> bool:
        """Detect ATP-assisted GTP transfer to the tRNA(His) 5' end."""
        left_ids = self._participant_ids(left)
        right_ids = self._participant_ids(right)
        if {CHEBI_ATP, CHEBI_GTP, CHEBI_H2O} - left_ids:
            return False
        if {CHEBI_AMP, CHEBI_DIPHOSPHATE} - right_ids:
            return False

        text = " ".join(
            [label]
            + [self._participant_text(participant) for participant in left + right]
        ).lower()
        return "trna(his)" in text and "phospho-guanosine" in text

    def _is_nucleoside_triphosphate_donor(self, participant: Participant) -> bool:
        text = self._participant_text(participant).lower()
        return participant.chebi_id in self.DONOR_IDS or any(
            marker in text for marker in GENERIC_TRIPHOSPHATE_DONOR_MARKERS
        )

    @staticmethod
    def _carbon_count(participant: Participant) -> int:
        """Count carbon atoms."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6)

    @staticmethod
    def _nitrogen_count(participant: Participant) -> int:
        """Count nitrogen atoms."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 7)

    @staticmethod
    def _phosphorus_count(participant: Participant) -> int:
        """Count phosphorus atoms, using CHEBI when structures are absent for phosphate byproducts."""
        mol = participant.get_mol()
        if mol is not None:
            return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 15)
        if participant.chebi_id == CHEBI_PHOSPHATE:
            return 1
        if participant.chebi_id in {CHEBI_DIPHOSPHATE, CHEBI_POLYPHOSPHATE}:
            return 2
        return 0

    @staticmethod
    def _has_water(participants: list[Participant]) -> bool:
        return any(participant.chebi_id == CHEBI_H2O for participant in participants)

    @staticmethod
    def _participant_ids(participants: list[Participant]) -> set[str]:
        return {
            participant.chebi_id for participant in participants if participant.chebi_id
        }

    @staticmethod
    def _participant_text(participant: Participant) -> str:
        return " ".join(
            part for part in (participant.name, participant.chebi_id) if part
        )
