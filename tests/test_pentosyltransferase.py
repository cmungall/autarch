"""Focused tests for pentosyltransferase coverage gaps."""

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_DIPHOSPHATE, CHEBI_H_PLUS, CHEBI_UDP
from autarch.ontology.pentosyltransferase import Pentosyltransferase

CHEBI_DOLICHYL_PHOSPHATE = "CHEBI:57683"
CHEBI_DOLICHYL_XYLOSYL_PHOSPHATE = "CHEBI:58096"
CHEBI_DTDP = "CHEBI:58369"
CHEBI_DTDP_DIHYDROSTREPTOSE = "CHEBI:57631"
CHEBI_METHYLTHIOADENOSINE = "CHEBI:17509"
CHEBI_METHYLTHIORIBOSE_PHOSPHATE = "CHEBI:58533"
CHEBI_PHOSPHATE = "CHEBI:16838"
CHEBI_UDP_XYLOSE = "CHEBI:57632"


def _p(
    name: str,
    chebi_id: str | None = None,
    smiles: str | None = None,
) -> Participant:
    return Participant(name=name, chebi_id=chebi_id, smiles=smiles)


def test_accepts_udp_xylose_transfer_to_existing_glycoprotein_sugar() -> None:
    reaction = Reaction(
        left_participants=[
            _p("3-O-(beta-D-glucosyl)-L-seryl-[EGF-like domain protein]"),
            _p("UDP-alpha-D-xylose", CHEBI_UDP_XYLOSE),
        ],
        right_participants=[
            _p(
                "3-O-[alpha-D-xylosyl-(1->3)-beta-D-glucosyl]-"
                "L-seryl-[EGF-like domain protein]"
            ),
            _p("UDP", CHEBI_UDP),
            _p("H(+)", CHEBI_H_PLUS),
        ],
    )

    result = Pentosyltransferase().check_membership(reaction)

    assert result.is_member is True


def test_accepts_lipid_linked_xylose_transfer_to_seryl_protein() -> None:
    reaction = Reaction(
        left_participants=[
            _p(
                "a di-trans,poly-cis-dolichyl D-xylosyl phosphate",
                CHEBI_DOLICHYL_XYLOSYL_PHOSPHATE,
            ),
            _p("L-seryl-[protein]"),
        ],
        right_participants=[
            _p("3-O-(beta-D-xylosyl)-L-seryl-[protein]"),
            _p("a di-trans,poly-cis-dolichyl phosphate", CHEBI_DOLICHYL_PHOSPHATE),
            _p("H(+)", CHEBI_H_PLUS),
        ],
    )

    result = Pentosyltransferase().check_membership(reaction)

    assert result.is_member is True


def test_accepts_dtdp_dihydrostreptose_transfer_to_phosphorylated_acceptor() -> None:
    reaction = Reaction(
        left_participants=[
            _p("dTDP-L-dihydrostreptose", CHEBI_DTDP_DIHYDROSTREPTOSE),
            _p("streptidine 6-phosphate"),
        ],
        right_participants=[
            _p("O-(1->4)-alpha-L-dihydrostreptosyl-streptidine 6-phosphate"),
            _p("compound_CC1=CN([C@H]2C[", CHEBI_DTDP),
            _p("H(+)", CHEBI_H_PLUS),
        ],
    )

    result = Pentosyltransferase().check_membership(reaction)

    assert result.is_member is True


def test_accepts_methylthioadenosine_phosphorolysis() -> None:
    reaction = Reaction(
        left_participants=[
            _p(
                "S-methyl-5'-thioadenosine",
                CHEBI_METHYLTHIOADENOSINE,
                "CSC[C@H]1O[C@@H](N2C=NC3=C2N=CN=C3N)[C@H](O)[C@@H]1O",
            ),
            _p("phosphate", CHEBI_PHOSPHATE, "O=P([O-])([O-])O"),
        ],
        right_participants=[
            _p(
                "5-(methylsulfanyl)-alpha-D-ribose 1-phosphate",
                CHEBI_METHYLTHIORIBOSE_PHOSPHATE,
                "CSC[C@H]1O[C@H](OP(=O)([O-])[O-])[C@H](O)[C@@H]1O",
            ),
            _p("adenine", smiles="NC1=C2N=CNC2=NC=N1"),
        ],
    )

    result = Pentosyltransferase().check_membership(reaction)

    assert result.is_member is True


def test_rejects_udp_xylose_without_added_pentosyl_product_marker() -> None:
    reaction = Reaction(
        left_participants=[
            _p("methanol"),
            _p("UDP-alpha-D-xylose", CHEBI_UDP_XYLOSE),
        ],
        right_participants=[
            _p("methyl glucoside"),
            _p("UDP", CHEBI_UDP),
            _p("H(+)", CHEBI_H_PLUS),
        ],
    )

    result = Pentosyltransferase().check_membership(reaction)

    assert result.is_member is False


def test_rejects_prpp_release_without_pentose_substrate() -> None:
    reaction = Reaction(
        left_participants=[
            _p("acetate"),
            _p("diphosphate", CHEBI_DIPHOSPHATE),
        ],
        right_participants=[
            _p(
                "5-phospho-alpha-D-ribose 1-diphosphate",
                smiles="O=P([O-])([O-])OC[C@H]1O[C@H](OP(=O)([O-])OP(=O)([O-])[O-])[C@H](O)[C@@H]1O",
            ),
            _p("acetyl group"),
        ],
    )

    result = Pentosyltransferase().check_membership(reaction)

    assert result.is_member is False
