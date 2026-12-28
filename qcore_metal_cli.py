"""Shared terminal entry point for explicit metal-environment analysis."""
from dataclasses import replace
from pathlib import Path

from qcore_metal import CoordinationCriteria, analyze_metals, extract_environment, write_analysis
from qcore_spatial import calcular_grids


def prompt_metal_coordination(atoms, read, export_fragment):
    """Analyze one selected universe with optional grid and residue-fragment export."""
    if not atoms:
        print("No selected structural atoms.")
        return
    try:
        criteria = CoordinationCriteria()
        overrides = read("Optional first-shell cutoffs (metal:donor:angstrom, comma-separated; Enter = defaults): ").strip()
        if overrides:
            pairs = dict(criteria.pair_cutoffs)
            for spec in overrides.split(","):
                metal, donor, cutoff = spec.split(":")
                pairs[(metal.strip().upper(), donor.strip().upper())] = float(cutoff)
            criteria = replace(criteria, pair_cutoffs=pairs)

        subdivisions = read("Optional grid dimensions nx,ny,nz (Enter = no grid): ").strip()
        grids = None
        if subdivisions:
            shape = tuple(int(part.strip()) for part in subdivisions.split(","))
            if len(shape) != 3:
                raise ValueError("Enter exactly three grid subdivision counts.")
            bounds = {axis: (min(getattr(a, axis) for a in atoms),
                             max(getattr(a, axis) for a in atoms)) for axis in "xyz"}
            grids = calcular_grids(bounds, *shape)

        radius = float(read("Neighboring residue radius in angstrom (Enter = 0): ").strip() or 0)
        output = read("Metal environment JSON filename (Enter = metal_environments.json): ").strip()
        output = Path(output or "metal_environments.json")
        if output.suffix.lower() != ".json":
            output = output.with_suffix(".json")
        result = analyze_metals(atoms, criteria=criteria, grids=grids, neighbor_radius=radius)
        write_analysis(output, result)
        centers = result["centers"]
        print(f"Exported {len(centers)} metal center(s) and {len(result['clusters'])} cluster record(s) to {output}.")
        print("Distance-based contacts are geometric candidates. Deposited evidence is reported separately.")
        if not centers:
            return
        for number, center in enumerate(centers, 1):
            print(f"{number} - {center.get('identity', center.get('metal', 'metal center'))}")
        choice = read("Optional center number for structural fragment export (Enter = finish): ").strip()
        if choice:
            index = int(choice) - 1
            if not 0 <= index < len(centers):
                raise ValueError("Center number is outside the exported list.")
            selected = extract_environment(atoms, centers[index], neighbor_radius=radius)
            path = read("Fragment mmCIF filename (Enter = metal_fragment.cif): ").strip() or "metal_fragment.cif"
            if not path.lower().endswith(".cif"):
                path += ".cif"
            export_fragment(selected, path)
            print(f"Exported {len(selected)} original-coordinate atom(s) with an identity sidecar.")
    except (ValueError, TypeError, OSError) as error:
        print(f"Metal analysis: {error}")
