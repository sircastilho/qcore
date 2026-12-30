"""One-site deposited alternatives. No weights, cross-site products or ensemble claims."""
from types import SimpleNamespace
from qcore_identity import selected_rows, residue_key


def single_alternates(structure, model_id=None):
    """Yield default, then each same-component residue switch, in source order.

    Each case returns (metadata, atoms) in the full selected model. Compare
    residues by canonical identity. Atom keys and coverage may change.
    """
    def select(overrides=None):
        return [SimpleNamespace(**row) for row in selected_rows(structure, model_id, overrides)]

    default = select()
    if not default:
        raise ValueError("No selected atoms")
    yield dict(site=None, model=default[0].modelo, source=default[0].source_id), default
    seen = set()
    for a in default:
        key = residue_key(a)
        if key in seen:
            continue
        seen.add(key)
        prov = a.conformer_provenance
        options = sorted({r["altloc"] for r in prov["excluded_sites"]
                          if r["component"] == a.residuo and r["altloc"] and r["altloc"] != prov["choice"]})
        for alt in options:
            members = select({a.source_row:alt})
            changed = [b for b in members if residue_key(b) == key]
            if not changed or {b.altloc for b in changed if b.altloc} != {alt}:
                raise ValueError("Ambiguous component or conformer override")
            yield dict(site=key._asdict(), before=prov["choice"], after=alt,
                       override_row=a.source_row, coverage_warning=prov["alternate_atom_coverage_differs"],
                       previous_rows=[b.source_row for b in default if residue_key(b)==key],
                       replacement_rows=[b.source_row for b in changed]), members
