"""Bio.PDB structure builder for PDB files that list atoms after other residues."""

from Bio.PDB.StructureBuilder import StructureBuilder


class ResumedResidueBuilder(StructureBuilder):
    """Add HETATM atoms listed after other residues to their residue; Bio.PDB drops them."""

    def init_residue(self, resname, field, resseq, icode):
        hetero = f"H_{resname}" if field == "H" else field
        if hetero != " " and self.chain.has_id((hetero, resseq, icode)):
            self.residue = self.chain[(hetero, resseq, icode)]
        else:
            super().init_residue(resname, field, resseq, icode)
