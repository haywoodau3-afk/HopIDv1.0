import numpy as np
import pytest

from markgray.hopID.structural_watermark import (
    Atom, AtomKey, Structure, enumerate_variants, load_structure,
    protected_residues, rotate_chi1, validate_variant,
)


def serine():
    coords = {"N": (-1., 1., 0.), "CA": (0., 0., 0.), "C": (0., -1., 0.),
              "O": (0., -2., 0.), "CB": (1.5, 0., 0.), "OG": (2., 1., 1.)}
    return Structure(tuple(Atom(AtomKey("A", 1, name), "SER", name[0], xyz, True)
                           for name, xyz in coords.items()))


def test_rotation_preserves_backbone_and_protected_residue():
    original = serine()
    rotated = rotate_chi1(original, ("A", 1, ""), 10)
    old = {a.key.name: a.xyz for a in original.atoms}
    new = {a.key.name: a.xyz for a in rotated.atoms}
    assert new["CA"] == old["CA"]
    assert new["CB"] == old["CB"]
    assert new["OG"] != old["OG"]
    assert np.linalg.norm(np.subtract(new["OG"], new["CB"])) == pytest.approx(np.linalg.norm(np.subtract(old["OG"], old["CB"])))
    assert not validate_variant(original, rotated, {("A", 1, "")})["accepted"]


def test_pdb_altloc_is_resolved_and_duplicate_rejected(tmp_path):
    p = tmp_path / "a.pdb"
    p.write_text("ATOM      1  CA ASER A   1       1.000   2.000   3.000  0.60 10.00           C  \n"
                 "ATOM      2  CA BSER A   1       4.000   5.000   6.000  0.40 10.00           C  \n")
    atoms = load_structure(p).atoms
    assert len(atoms) == 1 and atoms[0].xyz == (1., 2., 3.)
    p.write_text(p.read_text().splitlines(keepends=True)[0] * 2)
    with pytest.raises(ValueError):
        load_structure(p)


def test_noop_and_no_protected_edits():
    original = serine()
    assert list(enumerate_variants(original, {("A", 1, "")})) == [original]
    assert validate_variant(original, original, set())["accepted"]
    assert ("A", 1, "") in protected_residues(original, explicit={("A", 1, "")})


def test_cif_author_identifiers_and_links_survive_record_reordering(tmp_path):
    p = tmp_path / "sample.cif"
    header = """data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.type_symbol
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
"""
    rows = ["ATOM CA SER X 1 42 A C 0 0 0\n", "ATOM OG SER X 1 42 A O 1 1 0\n"]
    p.write_text(header + "".join(rows))
    first = load_structure(p)
    p.write_text(header + "".join(reversed(rows)))
    assert load_structure(p) == first
    assert first.atoms[0].key == AtomKey("A", 42, "CA")


def test_changed_backbone_is_rejected_even_without_explicit_protection():
    original = serine()
    from dataclasses import replace
    variant = replace(original, atoms=tuple(
        replace(a, xyz=(4., 4., 4.)) if a.key.name == "CA" else a for a in original.atoms))
    assert "protected or fixed atom changed" in validate_variant(original, variant)["reasons"]
