"""Synthetic histidine site-label sensitivity for a single selected Cu protein."""
from collections import defaultdict

import numpy as np

from qcore_identity import residue_key
from qcore_workflow import coordinates


def alternative(atoms, q):
    """Set both ring-N labels to +1 only if both are >3 Å from every Cu.

    Mimic the binary site convention for Arg. This extreme protonation
    scenario supplies dimensionless preferences, not partial charges, net
    residue charges or pH predictions. The inclusive proximity exclusion is
    a sensitivity guard, not a coordination assignment. Skip incomplete rings
    missing either N. Retain all deposited atoms, geometry and other labels.
    """
    labels = np.array(q, dtype=float, copy=True)
    if labels.shape != (len(atoms),) or not np.isfinite(labels).all():
        raise ValueError("Expected one finite label per atom")
    xyz = coordinates(atoms)
    copper = [i for i, a in enumerate(atoms) if a.tipo_atomo.upper() == "CU"]
    if not copper or not np.isfinite(xyz).all():
        raise ValueError("Expected a copper protein with finite coordinates")
    sites = defaultdict(list)
    for i, a in enumerate(atoms):
        if (a.component_class == "standard_amino_acid" and a.residuo == "HIS"
                and a.nome in ("ND1", "NE2") and a.tipo_atomo.upper() == "N"):
            sites[residue_key(a)].append(i)
    for indices in sites.values():
        if sorted(atoms[i].nome for i in indices) == ["ND1", "NE2"]:
            distances = np.linalg.norm(xyz[indices, None] - xyz[copper], axis=-1)
            if distances.min() > 0.30:
                labels[indices] = 1
    return labels
