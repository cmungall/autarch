"""hexosyltransferase.

Catalysis of the transfer of a hexosyl group from one compound (donor) to
another (acceptor).
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_CDP,
    CHEBI_CMP,
    CHEBI_DIPHOSPHATE,
    CHEBI_GDP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_O2,
    CHEBI_PHOSPHATE,
    CHEBI_UDP,
    CHEBI_UMP,
    CHEBI_UTP,
    CHEBI_CTP,
)
from autarch.ontology.glycosyltransferase import (
    CHEBI_ASPARAGINYL_PROTEIN,
    CHEBI_DOLICHYL_DIPHOSPHATE,
    CHEBI_DOLICHYL_DIPHOSPHOOLIGOSACCHARIDE,
    CHEBI_N_OLIGOSACCHARYL_ASPARAGINYL_PROTEIN,
    Glycosyltransferase,
)

CHEBI_GMP = "CHEBI:58115"
CHEBI_DTDP = "CHEBI:58369"
PHOSPHATE_IDS = {CHEBI_PHOSPHATE, "CHEBI:16838", "CHEBI:18367"}
NAMED_HEXOSYL_PRODUCT_MARKERS = (
    "glca",
    "glcnac",
    "glucosaminyl",
    "glucosyl",
    "glucuron",
    "galactosyl",
    "mannac",
    "mannosaminyl",
    "fucnac",
    "fructofuranosyl",
    "fructosyl",
    "rhamnosyl",
)
NAMED_HEXOFURANOSE_MARKERS = (
    "fruct",
    "kestose",
    "raffinose",
    "stachyose",
    "sucrose",
)


class Hexosyltransferase(Glycosyltransferase):
    """hexosyltransferase.

    Catalysis of the transfer of a hexosyl group from one compound (donor) to
    another (acceptor).
    """

    GO_ID = "GO:0016758"
    EC_NUMBER_PREFIX = "2.4.1.-"
    NUCLEOTIDE_HEXOSE_DONOR_IDS = {
        "CHEBI:18066",  # UDP-D-glucose
        "CHEBI:18307",  # UDP-D-galactose
        "CHEBI:58885",  # UDP-alpha-D-glucose(2-)
        "CHEBI:66914",  # UDP-alpha-D-galactose(2-)
        "CHEBI:57705",  # UDP-N-acetyl-alpha-D-glucosamine
        "CHEBI:58052",  # UDP-alpha-D-glucuronate
        "CHEBI:67138",  # UDP-N-acetyl-alpha-D-galactosamine
        "CHEBI:68623",  # UDP-N-acetyl-alpha-D-mannosamine
        "CHEBI:83836",  # UDP-rhamnose
        "CHEBI:57527",  # GDP-mannose
        "CHEBI:57273",  # GDP-fucose
        "CHEBI:62230",  # GDP-glucose
        "CHEBI:57498",  # ADP-alpha-D-glucose
        "CHEBI:76533",  # NDP-alpha-D-glucose
        "CHEBI:57930",  # dTDP-linked deoxyhexose
        "CHEBI:57510",  # dTDP-beta-L-rhamnose
        "CHEBI:68493",  # dTDP-4-acetamido-4,6-dideoxy-alpha-D-galactose
        "CHEBI:70731",  # UDP-ManNAcA
        "CHEBI:70784",  # CDP-abequose
    }
    FREE_NDP_PRODUCTS = {CHEBI_UDP, CHEBI_GDP, CHEBI_ADP, CHEBI_CDP, CHEBI_DTDP}
    FREE_NMP_PRODUCTS = {CHEBI_UMP, CHEBI_CMP, CHEBI_GMP}
    NTP_REACTANTS = {CHEBI_ATP, CHEBI_GTP, CHEBI_UTP, CHEBI_CTP}
    LEFT_SPECTATOR_CHEBIS = {CHEBI_H2O, CHEBI_H_PLUS}
    RIGHT_SPECTATOR_CHEBIS = {CHEBI_H2O, CHEBI_H_PLUS}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for EC 2.4.1-style hexosyl transfer chemistry."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not hexosyl transfer",
            )

        forward_result = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
        )
        if forward_result.is_member:
            return forward_result

        reverse_result = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
        )
        if reverse_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse_result.explanation} (reverse reaction orientation)",
            )

        return forward_result

    def _check_direction(
        self,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> ClassificationResult:
        """Evaluate one reaction orientation."""
        left_reactive = [
            participant
            for participant in left_participants
            if participant.chebi_id not in self.LEFT_SPECTATOR_CHEBIS
        ]
        right_reactive = [
            participant
            for participant in right_participants
            if participant.chebi_id not in self.RIGHT_SPECTATOR_CHEBIS
        ]
        has_water = any(
            participant.chebi_id == CHEBI_H2O
            for participant in left_participants + right_participants
        )
        if self._is_hexose_donor_synthesis(left_reactive, right_reactive):
            return ClassificationResult(
                is_member=False,
                explanation="Nucleotide-sugar donor synthesis, not hexosyl transfer",
            )

        if self._is_hexose_donor_interconversion(left_reactive, right_reactive):
            return ClassificationResult(
                is_member=False,
                explanation="Nucleotide-sugar interconversion, not transfer to an external acceptor",
            )

        if self._is_phosphoglycosyl_transferase(left_reactive, right_reactive):
            return ClassificationResult(
                is_member=False,
                explanation="Phosphoglycosyl transferase chemistry transfers hexose-phosphate, not hexose",
            )

        if self._is_nucleotide_hexosyl_transfer(left_reactive, right_reactive):
            return ClassificationResult(
                is_member=True,
                explanation="Hexosyltransferase: nucleotide-hexose donor transfers a hexosyl group to an acceptor",
            )

        if self._is_lipid_linked_oligosaccharyl_transfer(
            left_reactive,
            right_reactive,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hexosyltransferase: lipid-linked oligosaccharyl donor transfers hexosyl-containing oligosaccharide to protein",
            )

        if self._is_hexose_phosphorylase(left_reactive, right_reactive):
            return ClassificationResult(
                is_member=True,
                explanation="Hexosyltransferase: phosphate accepts a transferred hexosyl group",
            )

        if not has_water and self._is_fructan_transglycosylation(
            left_reactive,
            right_reactive,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hexosyltransferase: sucrose donates fructosyl group to extend a fructan acceptor",
            )

        if (
            not has_water
            and self._is_carbohydrate_transglycosylation(
                left_reactive,
                right_reactive,
            )
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Hexosyltransferase: carbohydrate donor transfers a hexosyl group to another acceptor",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No hexosyl-transfer pattern detected",
        )

    @classmethod
    def _is_hexose_donor_synthesis(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Detect nucleotide-sugar biosynthesis rather than glycosyl transfer."""
        has_ntp = any(
            participant.chebi_id in cls.NTP_REACTANTS
            for participant in left_participants
        )
        has_hexose_phosphate = any(
            cls._is_free_hexose_phosphate(participant)
            for participant in left_participants
        )
        has_nucleotide_hexose = any(
            participant.chebi_id in cls.NUCLEOTIDE_HEXOSE_DONOR_IDS
            for participant in right_participants
        )
        has_phosphate_byproduct = any(
            participant.chebi_id in PHOSPHATE_IDS | {CHEBI_DIPHOSPHATE}
            for participant in right_participants
        )
        return (
            has_ntp
            and has_hexose_phosphate
            and has_nucleotide_hexose
            and has_phosphate_byproduct
        )

    @classmethod
    def _is_phosphoglycosyl_transferase(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Detect phosphoglycosyl transferases that release NMP rather than NDP."""
        has_hexose_donor = any(
            participant.chebi_id in cls.NUCLEOTIDE_HEXOSE_DONOR_IDS
            for participant in left_participants
        )
        has_nmp_product = any(
            participant.chebi_id in cls.FREE_NMP_PRODUCTS
            for participant in right_participants
        )
        return has_hexose_donor and has_nmp_product

    @classmethod
    def _is_nucleotide_hexosyl_transfer(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Detect direct transfer from a nucleotide-hexose donor."""
        has_hexose_donor = any(
            participant.chebi_id in cls.NUCLEOTIDE_HEXOSE_DONOR_IDS
            for participant in left_participants
        )
        has_ndp_product = any(
            cls._is_free_ndp_product(participant) for participant in right_participants
        )
        has_acceptor = any(
            participant.chebi_id not in cls.NUCLEOTIDE_HEXOSE_DONOR_IDS
            and participant.chebi_id not in PHOSPHATE_IDS | {CHEBI_DIPHOSPHATE}
            for participant in left_participants
        )
        has_hexosylated_product = any(
            participant.chebi_id not in cls.FREE_NDP_PRODUCTS
            and (
                cls._is_hexose_related(participant)
                or cls._has_named_hexosyl_product(participant)
            )
            for participant in right_participants
        )
        return (
            has_hexose_donor
            and has_ndp_product
            and has_acceptor
            and has_hexosylated_product
        )

    @staticmethod
    def _is_lipid_linked_oligosaccharyl_transfer(
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Detect dolichyl-linked oligosaccharyl transfer to protein."""
        left_ids = {participant.chebi_id for participant in left_participants}
        right_ids = {participant.chebi_id for participant in right_participants}
        return {
            CHEBI_DOLICHYL_DIPHOSPHOOLIGOSACCHARIDE,
            CHEBI_ASPARAGINYL_PROTEIN,
        } <= left_ids and {
            CHEBI_N_OLIGOSACCHARYL_ASPARAGINYL_PROTEIN,
            CHEBI_DOLICHYL_DIPHOSPHATE,
        } <= right_ids

    @classmethod
    def _is_free_ndp_product(cls, participant: Participant) -> bool:
        """Check for released nucleotide diphosphate carriers."""
        if participant.chebi_id in cls.FREE_NDP_PRODUCTS:
            return True
        name = (participant.name or "").lower()
        return "ribonucleoside 5'-diphosphate" in name

    @classmethod
    def _is_hexose_phosphorylase(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Detect phosphorolysis/synthesis within the EC 2.4.1 branch."""
        has_phosphate = any(
            participant.chebi_id in PHOSPHATE_IDS for participant in left_participants
        )
        if not has_phosphate:
            return False
        if any(
            participant.chebi_id in cls.NTP_REACTANTS
            for participant in left_participants + right_participants
        ):
            return False
        if any(
            participant.chebi_id in cls.NUCLEOTIDE_HEXOSE_DONOR_IDS
            for participant in left_participants + right_participants
        ):
            return False
        if any(
            participant.chebi_id in cls.FREE_NDP_PRODUCTS | cls.FREE_NMP_PRODUCTS
            for participant in left_participants + right_participants
        ):
            return False
        has_hexose_donor = any(
            cls._is_hexose_related(participant)
            and cls._is_larger_hexosyl_donor(participant)
            for participant in left_participants
        )
        has_hexose_phosphate = any(
            cls._is_free_hexose_phosphate(participant)
            for participant in right_participants
        )
        has_hexose_product = any(
            cls._is_hexose_related(participant) for participant in right_participants
        )
        return has_hexose_donor and has_hexose_phosphate and has_hexose_product

    @classmethod
    def _is_fructan_transglycosylation(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Detect sucrose-dependent fructan extension."""
        left_text = cls._side_text(left_participants)
        right_text = cls._side_text(right_participants)
        return (
            "sucrose" in left_text
            and "fructofuranosyl" in left_text
            and "fructofuranosyl" in right_text
            and "(n+1)" in right_text
            and "glucose" in right_text
        )

    @classmethod
    def _is_carbohydrate_transglycosylation(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Detect transfer between carbohydrate or glycoside donors/acceptors."""
        if any(
            participant.chebi_id
            in cls.NTP_REACTANTS | cls.FREE_NDP_PRODUCTS | cls.FREE_NMP_PRODUCTS
            for participant in left_participants + right_participants
        ):
            return False
        if any(
            participant.chebi_id == CHEBI_O2
            for participant in left_participants + right_participants
        ):
            return False
        if any(
            participant.chebi_id == CHEBI_H2O
            for participant in left_participants + right_participants
        ):
            return False
        if any(
            participant.chebi_id in PHOSPHATE_IDS | {CHEBI_DIPHOSPHATE}
            for participant in left_participants + right_participants
        ):
            return False
        if len(left_participants) == 1 and len(right_participants) == 1:
            return False

        left_hexose_like = sum(
            cls._hexose_like_ring_count(participant) * participant.count
            for participant in left_participants
        )
        right_hexose_like = sum(
            cls._hexose_like_ring_count(participant) * participant.count
            for participant in right_participants
        )
        left_largest_glycosylated_participant = max(
            (cls._hexose_like_ring_count(participant) for participant in left_participants),
            default=0,
        )
        right_largest_glycosylated_participant = max(
            (cls._hexose_like_ring_count(participant) for participant in right_participants),
            default=0,
        )
        return (
            left_hexose_like >= 2
            and right_hexose_like >= 2
            and right_largest_glycosylated_participant
            > left_largest_glycosylated_participant
        )

    @classmethod
    def _is_hexose_donor_interconversion(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Detect nucleotide-sugar synthases and interconversions within the donor pool."""
        allowed_chebis = (
            cls.NUCLEOTIDE_HEXOSE_DONOR_IDS
            | cls.FREE_NDP_PRODUCTS
            | cls.FREE_NMP_PRODUCTS
            | cls.NTP_REACTANTS
            | PHOSPHATE_IDS
            | {CHEBI_DIPHOSPHATE}
        )
        all_participants = left_participants + right_participants
        if not all(
            participant.chebi_id in allowed_chebis
            or cls._is_free_hexose_phosphate(participant)
            for participant in all_participants
        ):
            return False
        has_donor = any(
            participant.chebi_id in cls.NUCLEOTIDE_HEXOSE_DONOR_IDS
            for participant in all_participants
        )
        has_hexose_phosphate = any(
            cls._is_free_hexose_phosphate(participant)
            for participant in all_participants
        )
        return has_donor and has_hexose_phosphate

    @classmethod
    def _is_hexose_related(cls, participant: Participant) -> bool:
        """Check for free or conjugated hexose/hexuronate-like participation."""
        if participant.chebi_id in cls.NUCLEOTIDE_HEXOSE_DONOR_IDS:
            return True
        if cls._has_hexose_like_ring(participant):
            return True

        return cls._is_hexose_phosphate(participant)

    @classmethod
    def _is_hexose_phosphate(cls, participant: Participant) -> bool:
        """Check for a phosphorylated hexose-like species."""
        counts = cls._element_counts(participant)
        if counts["P"] == 0 or counts["S"] != 0:
            return False
        return cls._has_hexose_like_ring(participant)

    @classmethod
    def _is_free_hexose_phosphate(cls, participant: Participant) -> bool:
        """Check for a small free hexose phosphate in the donor pool."""
        if not cls._is_hexose_phosphate(participant):
            return False
        counts = cls._element_counts(participant)
        return counts["C"] <= 6 and counts["P"] <= 2

    @classmethod
    def _is_larger_hexosyl_donor(cls, participant: Participant) -> bool:
        """Check for a donor larger than a single phosphorylated hexose."""
        counts = cls._element_counts(participant)
        return counts["C"] > 6 or cls._hexose_like_ring_count(participant) > 1

    @staticmethod
    def _element_counts(participant: Participant) -> dict[str, int]:
        """Count elements in a participant."""
        mol = participant.get_mol()
        counts = {"C": 0, "O": 0, "N": 0, "P": 0, "S": 0}
        if mol is None:
            return counts
        for atom in mol.GetAtoms():
            symbol = atom.GetSymbol()
            if symbol in counts:
                counts[symbol] += 1
        return counts

    @staticmethod
    def _has_hexose_like_ring(participant: Participant) -> bool:
        """Check for a hexose-like pyranose or furanose ring."""
        return Hexosyltransferase._hexose_like_ring_count(participant) > 0

    @staticmethod
    def _hexose_like_ring_count(participant: Participant) -> int:
        """Count oxygen-containing rings consistent with hexose residues."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        hexose_like_rings = 0
        ring_info = mol.GetRingInfo()
        for ring in ring_info.AtomRings():
            ring_size = len(ring)
            if ring_size not in {5, 6}:
                continue
            ring_atoms = [mol.GetAtomWithIdx(index) for index in ring]
            oxygen_in_ring = sum(1 for atom in ring_atoms if atom.GetAtomicNum() == 8)
            carbon_in_ring = sum(1 for atom in ring_atoms if atom.GetAtomicNum() == 6)
            if oxygen_in_ring != 1:
                continue
            min_ring_carbons = 5 if ring_size == 6 else 4
            if carbon_in_ring < min_ring_carbons:
                continue
            hetero_substituents = 0
            exocyclic_carbon_substituents = 0
            ring_atom_ids = set(ring)
            for atom_index in ring:
                atom = mol.GetAtomWithIdx(atom_index)
                for neighbor in atom.GetNeighbors():
                    if neighbor.GetIdx() in ring_atom_ids:
                        continue
                    if neighbor.GetAtomicNum() == 6:
                        exocyclic_carbon_substituents += 1
                    if neighbor.GetAtomicNum() in {7, 8, 15}:
                        hetero_substituents += 1
                        break
            min_exocyclic_carbons = 1 if ring_size == 6 else 2
            name = (participant.name or "").lower()
            if ring_size == 5 and any(
                marker in name for marker in NAMED_HEXOFURANOSE_MARKERS
            ):
                min_exocyclic_carbons = 1
            if (
                hetero_substituents >= 2
                and exocyclic_carbon_substituents >= min_exocyclic_carbons
            ):
                hexose_like_rings += 1
        return hexose_like_rings

    @staticmethod
    def _side_text(participants: list[Participant]) -> str:
        """Join participant names for polymer wording checks."""
        return " + ".join((participant.name or "").lower() for participant in participants)

    @staticmethod
    def _has_named_hexosyl_product(participant: Participant) -> bool:
        """Check no-structure products for explicit hexosyl residue wording."""
        name = (participant.name or "").lower()
        return any(marker in name for marker in NAMED_HEXOSYL_PRODUCT_MARKERS)
