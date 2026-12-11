"""Ordinal PDB parsing and fail-closed ML/MM atom identity resolution."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import math
from pathlib import Path
import re
from typing import Any, Sequence

from mlmm.domain.add_elem_info import guess_element
from mlmm.io.structure_formats import (
    AtomSiteRecord,
    CoordinateTemplate,
    _hy36decode,
    coordinate_template_for,
    is_cif_path,
    read_mmcif_atom_sites,
    read_pdb_atom_sites,
)


INTERNAL_MODEL_IDS = "REMARK 999 MLMM INTERNAL ATOM IDENTIFIERS\n"


def has_internal_model_ids(path: Path) -> bool:
    with path.open(encoding="utf-8", errors="replace") as handle:
        return handle.readline() == INTERNAL_MODEL_IDS


@dataclass(frozen=True)
class PDBOrdinalAtom:
    """One PDB atom with distinct file-order and deposited serial indices."""

    idx: int
    serial: int | str
    record_name: str
    atom_name: str
    altloc: str
    resname: str
    chain_id: str
    resseq: str
    icode: str
    elem: str
    coord: tuple[float, float, float]

    @property
    def id(self) -> str:
        """Legacy ML-region identity used by the existing selection contract."""

        return f"{self.atom_name} {self.resname} {self.resseq}"

    @property
    def structural_key(self) -> tuple[str, str, str, str, str, str]:
        """Identity retained by prepared PDB files, excluding serial/coordinates."""

        return (
            self.chain_id,
            self.resname,
            self.resseq,
            self.icode,
            self.atom_name,
            self.altloc,
        )


@dataclass(frozen=True)
class ResolvedMLMMAtoms:
    """One canonical mapping shared by ML/MM calculators and DFT workflows."""

    full_atoms: tuple[PDBOrdinalAtom, ...]
    model_indices: tuple[int, ...]
    link_pairs: tuple[tuple[int, int], ...]
    link_element_pairs: tuple[tuple[str, str], ...]


# CHEMISTRY-RULE:9 parm7 1-based atom indexing (NOT PDB serial).
# Use the 1-based ATOM/HETATM file position as `idx`. parm7 atoms (parmed) are
# renumbered 1..N sequentially after tleap, so PDB serial fields cannot be used
# as parm7 indices because serial gaps break `real.atoms[idx-1]` lookups.
def parse_pdb_ordinal_atoms(path: Path | str) -> list[PDBOrdinalAtom]:
    """Parse PDB atoms with one-based file ordinals independent of serial gaps."""

    source = Path(path)
    atoms: list[PDBOrdinalAtom] = []
    with source.open("r", encoding="utf-8", errors="replace") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            serial_field = line[6:11]
            try:
                serial: int | str = _hy36decode(5, serial_field)
            except ValueError:
                # Serial is diagnostic metadata, never the parm7 index.  Keep
                # an unusual deposited token without blocking ordinal mapping.
                serial = serial_field.strip()
            try:
                coord = (
                    float(line[30:38]),
                    float(line[38:46]),
                    float(line[46:54]),
                )
            except ValueError as exc:
                raise ValueError(
                    f"Invalid PDB coordinates at {source}:{line_number}."
                ) from exc
            if not all(math.isfinite(value) for value in coord):
                raise ValueError(
                    f"Non-finite PDB coordinates at {source}:{line_number}."
                )

            record_name = line[:6].strip().upper()
            atom_name = line[12:16].strip()
            resname = line[17:20].strip()
            elem = line[76:78].strip().title()
            if not elem:
                elem = str(
                    guess_element(line[12:16], resname, record_name == "HETATM") or ""
                ).title()
            if not elem:
                raise ValueError(
                    f"Cannot determine PDB element at {source}:{line_number}."
                )
            atoms.append(
                PDBOrdinalAtom(
                    idx=len(atoms) + 1,
                    serial=serial,
                    record_name=record_name,
                    atom_name=atom_name,
                    altloc=line[16:17].strip(),
                    resname=resname,
                    chain_id=line[21:22].strip(),
                    resseq=line[22:26].strip(),
                    icode=line[26:27].strip(),
                    elem=elem,
                    coord=coord,
                )
            )
    if not atoms:
        raise ValueError(f"No ATOM/HETATM records found in the input PDB: {source}")
    return atoms


def _selector_metadata(
    atoms: Sequence[PDBOrdinalAtom],
) -> list[dict[str, str | int]]:
    metadata: list[dict[str, str | int]] = []
    for atom in atoms:
        try:
            resseq: str | int = int(atom.resseq)
        except ValueError:
            resseq = atom.resseq
        metadata.append(
            {
                "name": atom.atom_name,
                "resname": atom.resname,
                "resseq": resseq,
                "chain": atom.chain_id,
                "icode": atom.icode,
                "element": atom.elem,
            }
        )
    return metadata


def _ordinal_atoms_from_sites(records: Sequence[AtomSiteRecord]) -> list[PDBOrdinalAtom]:
    return [
        PDBOrdinalAtom(
            idx=index, serial=index, record_name=record.group_pdb,
            atom_name=record.atom_name, altloc=record.altloc,
            resname=record.resname, chain_id=record.chain_id,
            resseq=(
                str(int(record.resseq))
                if re.fullmatch(r"[-+]?\d+", record.resseq) else record.resseq
            ),
            icode=record.icode, elem=record.element.title(),
            coord=(record.x, record.y, record.z),
        )
        for index, record in enumerate(records, start=1)
    ]


def reject_ambiguous_model_atom(label: str, match_count: int, *, hint: str) -> None:
    """Reject a model atom that identifies more than one input atom."""
    if match_count > 1:
        raise ValueError(f"model_pdb atom {label} matches {match_count} input atoms; {hint}")


class _ModelAtomNotFound(ValueError):
    pass


def _resolve_model_indices(
    full_atoms: Sequence[PDBOrdinalAtom],
    model_atoms: Sequence[PDBOrdinalAtom],
    *,
    allow_reordering: bool = False,
) -> tuple[int, ...]:
    for source_name, atoms in (("input PDB", full_atoms), ("model PDB", model_atoms)):
        nonblank = [atom for atom in atoms if atom.altloc]
        if nonblank:
            first = nonblank[0]
            raise ValueError(
                f"{source_name} contains nonblank altLoc '{first.altloc}' at "
                f"{first.chain_id or '-'}:{first.resname}:{first.resseq}"
                f"{first.icode}:{first.atom_name}; normalize alternate conformers "
                "before resolving the ML region."
            )

    by_key: dict[tuple[str, str, str, str, str, str], list[int]] = {}
    for atom in full_atoms:
        by_key.setdefault(atom.structural_key, []).append(atom.idx)

    resolved: list[int] = []
    seen_model: set[tuple[str, str, str, str, str, str]] = set()
    seen_full: set[int] = set()
    for model_atom in model_atoms:
        key = model_atom.structural_key
        label = (
            f"{model_atom.chain_id or '-'}:{model_atom.resname}:"
            f"{model_atom.resseq}{model_atom.icode}:{model_atom.atom_name}"
        )
        if key in seen_model:
            raise ValueError(f"model_pdb contains duplicate atom identity {label}.")
        seen_model.add(key)
        matches = by_key.get(key, [])
        if not matches:
            raise _ModelAtomNotFound(f"model_pdb atom {label} is absent from the input PDB.")
        reject_ambiguous_model_atom(
            label, len(matches), hint="retain unique chain and insertion-code identifiers."
        )
        idx = matches[0]
        full_atom = full_atoms[idx - 1]
        if full_atom.elem != model_atom.elem:
            raise ValueError(
                f"model_pdb atom {label} has element {model_atom.elem}, but the "
                f"matching input atom has element {full_atom.elem}."
            )
        if idx in seen_full:
            raise ValueError(
                f"Input atom ordinal {idx} is selected more than once by model_pdb."
            )
        seen_full.add(idx)
        resolved.append(idx)

    if not allow_reordering and resolved != sorted(resolved):
        raise ValueError(
            "model_pdb atom order differs from the input PDB; preserve full-system "
            "file order when creating the ML-region PDB."
        )
    return tuple(resolved)


def resolve_model_selection(
    input_pdb: Path, model_path: Path, *, allow_reordering: bool = False
) -> tuple[list[int], bool]:
    """Return zero-based input ordinals and whether the model needs rewriting."""
    input_template = coordinate_template_for(input_pdb)
    model_template = coordinate_template_for(model_path)
    model_is_cif = is_cif_path(model_path)
    if model_is_cif:
        records = read_mmcif_atom_sites(model_path)
        model_needs_bridge = True
    else:
        records, model_needs_bridge = read_pdb_atom_sites(
            model_path, normalize_altloc=input_template is not None,
        )
    internal_model = not model_is_cif and has_internal_model_ids(model_path)
    internal_records, _ = read_pdb_atom_sites(input_pdb, normalize_altloc=False)
    internal_atoms = _ordinal_atoms_from_sites(internal_records)
    model_atoms = _ordinal_atoms_from_sites(records)
    reorder = allow_reordering or input_template is not None
    if input_template is not None and not internal_model:
        author_atoms = _ordinal_atoms_from_sites(input_template.records)
        if model_template is not None:
            model_atoms = _ordinal_atoms_from_sites(model_template.records)
        try:
            indices = _resolve_model_indices(author_atoms, model_atoms, allow_reordering=reorder)
        except _ModelAtomNotFound as author_error:
            # Earlier extract versions could write a PDB wholly in bridge
            # numbering. Resolve the whole file in one namespace.
            if model_is_cif or model_template is not None:
                raise
            try:
                indices = _resolve_model_indices(internal_atoms, model_atoms, allow_reordering=reorder)
            except _ModelAtomNotFound:
                raise author_error from None
    else:
        if model_template is not None and input_template is None and not internal_model:
            model_atoms = _ordinal_atoms_from_sites(model_template.records)
            model_needs_bridge = True
        indices = _resolve_model_indices(internal_atoms, model_atoms, allow_reordering=reorder)
    return (
        [index - 1 for index in indices],
        model_needs_bridge or (input_template is not None and not internal_model)
        or indices != tuple(sorted(indices)),
    )


def _split_atom_spec_tokens(spec: str) -> list[str]:
    return [
        token
        for token in re.split(r"[\s/:`,\\]+", spec.strip().replace(" ", ","))
        if token
    ]


class AtomSpecNotFoundError(ValueError):
    """A valid atom selector did not match any input atom."""


def resolve_atom_spec_index(spec: str, atom_meta: Sequence[dict[str, Any]]) -> int:
    """Resolve 3-field or ``CHAIN:RESNAME:RESSEQ[ICODE]:ATOM`` selectors."""
    tokens = _split_atom_spec_tokens(spec)
    if len(tokens) not in {3, 4}:
        raise ValueError(
            f"Atom spec '{spec}' must have 3 fields (resname, resseq, atomname) "
            "or 4 fields including chain ID."
        )

    tokens_upper = [t.upper() for t in tokens]
    canonical_four = spec.count(":") == 3 and all(
        part.strip() for part in spec.split(":")
    )
    canonical_parts = [part.strip() for part in spec.split(":")] if canonical_four else []
    matches: list[int] = []
    for idx, meta in enumerate(atom_meta):
        resname = (meta.get("resname") or "").strip().upper()
        resseq = meta.get("resseq")
        atom = (meta.get("name") or "").strip().upper()
        chain_text = (meta.get("chain") or "").strip()
        chain = chain_text.upper()
        if resseq is None:
            continue
        resseq_text = str(resseq)
        if canonical_four:
            chain_token, resname_token, resseq_token, atom_token = canonical_parts
            numbered = re.fullmatch(
                r"(?P<number>[-+]?\d+)(?P<icode>[A-Za-z]?)", resseq_token
            )
            if numbered is not None:
                try:
                    same_resseq = int(numbered.group("number")) == int(resseq_text)
                except ValueError:
                    same_resseq = numbered.group("number") == resseq_text
                requested_icode = numbered.group("icode").upper()
                if requested_icode:
                    same_resseq = same_resseq and requested_icode == str(
                        meta.get("icode") or ""
                    ).upper()
            else:
                same_resseq = resseq_token.upper() == resseq_text.upper()
            is_match = (
                chain_token == chain_text
                and resname_token.upper() == resname
                and same_resseq
                and atom_token.upper() == atom
            )
        else:
            normalized_tokens = [
                str(int(token)) if re.fullmatch(r"[-+]?\d+", token) else token
                for token in tokens_upper
            ]
            expected = [resname, resseq_text, atom]
            if len(tokens) == 4:
                expected.append(chain)
            is_match = Counter(normalized_tokens) == Counter(expected)
        if is_match:
            matches.append(idx)

    if len(matches) == 1:
        return matches[0]
    if len(matches) > 1:
        raise ValueError(
            f"Atom spec '{spec}' matches {len(matches)} atoms; add chain ID as "
            "CHAIN:RESNAME:RESSEQ[ICODE]:ATOM or use an explicit atom index."
        )
    if len(tokens) == 4 and not canonical_four:
        raise AtomSpecNotFoundError(
            f"Atom spec '{spec}' did not match any atom. Use the positional "
            "CHAIN:RESNAME:RESSEQ[ICODE]:ATOM form for chain-qualified selectors."
        )
    raise AtomSpecNotFoundError(f"Atom spec '{spec}' did not match any atom.")


def _resolve_manual_links(
    full_atoms: Sequence[PDBOrdinalAtom],
    model_indices: Sequence[int],
    manual_links: Sequence[Sequence[str]],
    input_template: CoordinateTemplate | None,
) -> tuple[tuple[int, int], ...]:
    metadata = _selector_metadata(full_atoms)
    author_metadata = (
        _selector_metadata(_ordinal_atoms_from_sites(input_template.records))
        if input_template is not None else None
    )

    def resolve_selector(spec: str) -> int:
        if author_metadata is not None:
            try:
                return resolve_atom_spec_index(spec, author_metadata) + 1
            except AtomSpecNotFoundError:
                # Existing configurations may explicitly use bridge numbers.
                pass
        return resolve_atom_spec_index(spec, metadata) + 1

    model_set = set(model_indices)
    pairs: list[tuple[int, int]] = []
    seen_pairs: set[tuple[int, int]] = set()
    for pair_number, raw_pair in enumerate(manual_links, start=1):
        if len(raw_pair) != 2:
            raise ValueError(
                f"link_mlmm pair {pair_number} must contain exactly one ML and one "
                "MM atom selector."
            )
        ml_spec, mm_spec = (str(raw_pair[0]), str(raw_pair[1]))
        ml_idx = resolve_selector(ml_spec)
        mm_idx = resolve_selector(mm_spec)
        if ml_idx not in model_set:
            raise ValueError(
                f"link_mlmm pair {pair_number}: ML selector '{ml_spec}' is outside "
                "model_pdb."
            )
        if mm_idx in model_set:
            raise ValueError(
                f"link_mlmm pair {pair_number}: MM selector '{mm_spec}' is inside "
                "model_pdb."
            )
        pair = (ml_idx, mm_idx)
        if pair in seen_pairs:
            raise ValueError(
                f"link_mlmm repeats boundary pair {pair}."
            )
        seen_pairs.add(pair)
        pairs.append(pair)
    return tuple(pairs)


def _detect_link_pairs_from_topology(
    full_atoms: Sequence[PDBOrdinalAtom],
    model_indices: Sequence[int],
    topology: object,
) -> tuple[tuple[int, int], ...]:
    """Return ML/MM boundary bonds from the parm7 connectivity graph."""

    top_atoms = getattr(topology, "atoms", None)
    top_bonds = getattr(topology, "bonds", None)
    if top_atoms is None or top_bonds is None:
        raise ValueError(
            "Automatic link-H detection requires an Amber parm7 topology with "
            "atom and bond records."
        )
    if len(top_atoms) != len(full_atoms):
        raise ValueError(
            "Cannot detect ML/MM boundary bonds: input PDB and parm7 contain "
            f"different atom counts ({len(full_atoms)} != {len(top_atoms)})."
        )

    model_set = set(model_indices)
    elems = {atom.idx: atom.elem for atom in full_atoms}
    pairs: set[tuple[int, int]] = set()
    for bond in top_bonds:
        try:
            left = int(bond.atom1.idx) + 1
            right = int(bond.atom2.idx) + 1
        except (AttributeError, TypeError, ValueError) as exc:
            raise ValueError(
                "Automatic link-H detection found a malformed parm7 bond record."
            ) from exc
        left_is_ml = left in model_set
        right_is_ml = right in model_set
        if left_is_ml == right_is_ml:
            continue
        ml_idx, mm_idx = (left, right) if left_is_ml else (right, left)
        elem_pair = (elems[ml_idx], elems[mm_idx])
        if elem_pair not in {("C", "C"), ("C", "N"), ("N", "C")}:
            raise ValueError(
                "Unsupported ML/MM boundary bond in parm7: "
                f"ML atom {ml_idx} ({elem_pair[0]}) - MM atom {mm_idx} "
                f"({elem_pair[1]}). Move the ML boundary to a supported C-C, "
                "C-N, or N-C bond."
            )
        pair = (ml_idx, mm_idx)
        if pair in pairs:
            raise ValueError(f"The parm7 topology repeats boundary bond {pair}.")
        pairs.add(pair)

    ordered_pairs = sorted(pairs)
    return tuple(ordered_pairs)


def resolve_mlmm_atoms(
    input_pdb: Path | str,
    model_pdb: Path | str,
    manual_links: Sequence[Sequence[str]] | None = None,
    *,
    topology: object | None = None,
    input_template: CoordinateTemplate | None = None,
) -> ResolvedMLMMAtoms:
    """Resolve the model region and boundary links once, without fuzzy fallback.

    Automatic links are the parm7 bonds crossing the ML/MM selection. Coordinates
    are deliberately not used for bond perception. ``manual_links`` remains an
    explicit override for unusual topologies; an empty list disables link atoms.
    """

    full_atoms = tuple(parse_pdb_ordinal_atoms(input_pdb))
    model_atoms = tuple(parse_pdb_ordinal_atoms(model_pdb))
    model_indices = _resolve_model_indices(full_atoms, model_atoms)
    link_pairs = (
        _resolve_manual_links(
            full_atoms, model_indices, manual_links,
            input_template or coordinate_template_for(input_pdb),
        )
        if manual_links is not None
        else _detect_link_pairs_from_topology(full_atoms, model_indices, topology)
    )
    elem_by_idx = {atom.idx: atom.elem for atom in full_atoms}
    link_element_pairs = tuple(
        (elem_by_idx[ml_idx], elem_by_idx[mm_idx])
        for ml_idx, mm_idx in link_pairs
    )
    return ResolvedMLMMAtoms(
        full_atoms=full_atoms,
        model_indices=model_indices,
        link_pairs=link_pairs,
        link_element_pairs=link_element_pairs,
    )


__all__ = [
    "PDBOrdinalAtom",
    "ResolvedMLMMAtoms",
    "parse_pdb_ordinal_atoms",
    "resolve_mlmm_atoms",
]
