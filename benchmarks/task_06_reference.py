"""Independent fixed-column, single-deposit oracle for 6IQZ revision 2.2."""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

PDB = Path(__file__).resolve().parent / "structures/6IQZ/6IQZ.pdb"
DIGEST = "bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"


def selected():
    """Return serial -> (residue, xyz) for this one-model PDB only."""
    data = PDB.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("The oracle requires the archived 6IQZ PDB revision.")
    groups = defaultdict(list)
    for line in data.decode("ascii").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            key = (line[21], line[:6], line[17:20], int(line[22:26]), line[26])
            groups[key].append(line)
    atoms = {}
    for residue, rows in groups.items():
        choices = {row[16] for row in rows} - {" "}
        candidates = []
        for label in choices or {" "}:
            specific = [r for r in rows if r[16] == label]
            names = {r[12:16] for r in specific}
            members = specific + [r for r in rows if r[16] == " " and r[12:16] not in names]
            score = sum(Fraction(r[54:60].strip()) for r in specific) / len(specific)
            candidates.append((-score, -len(members), label, members))
        for row in min(candidates)[-1]:
            serial = int(row[6:11])
            if serial in atoms:
                raise ValueError("Serial collision in frozen PDB.")
            # Exact fractions of the binary64 inputs, not decimal grid edges.
            atoms[serial] = residue, tuple(Fraction(float(row[i:i+8])) for i in (30,38,46))
    return atoms


def _cells(atoms, ny):
    shape = (5, ny, 1)
    axes = list(zip(*(xyz for _, xyz in atoms.values())))
    cuts = [[min(axis) + (max(axis)-min(axis))*i/n for i in range(1,n)]
            for axis,n in zip(axes,shape)]
    groups = defaultdict(set)
    cells = {k:set() for k in product(*(range(n) for n in shape))}
    for serial,(residue,xyz) in atoms.items():
        groups[residue].add(serial)
        # Count internal faces reached. Equal coordinates belong on the right.
        index = tuple(sum(x >= face for face in faces) for x,faces in zip(xyz,cuts))
        cells[index].add(serial)
    result = {}
    for index,members in cells.items():
        residues = {atoms[s][0] for s in members}
        result[index] = members,set().union(*(groups[r] for r in residues))
    return result


def reference():
    """Return scenario -> cell -> (geometric serials, whole-residue serials)."""
    atoms = selected()
    chain = {s:a for s,a in atoms.items() if a[0][0] == "A"}
    return {f"{label}_{ny}":_cells(rows,ny)
            for ny in (5,6) for label,rows in (("all",atoms),("A",chain))}


if __name__ == "__main__":
    for key,cells in reference().items():
        print(key,len(cells),sum(len(g) for g,e in cells.values()),
              sum(len(e) for g,e in cells.values()),sum(not g for g,e in cells.values()))
