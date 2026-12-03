"""Evidence-bound sites and coordinate-frame-aware LightDock center selection."""
import math
from pathlib import Path

from ..structures.standardize import checked_file
from ..utils.core import digest

SITE_GUIDED = 'SITE_GUIDED'


def exact_fragment_mapping(target_sequence, reference_sequence, first, last):
    """Transfer a declared experimental construct segment by a unique exact match."""
    if type(first) is not int or type(last) is not int or not 1 <= first <= last <= len(reference_sequence):
        raise ValueError('Invalid experimental construct interval')
    fragment = reference_sequence[first-1:last]
    start = target_sequence.find(fragment)
    if start < 0 or target_sequence.find(fragment,start+1) >= 0 or set(fragment)-set('ACDEFGHIKLMNPQRSTVWY'):
        raise ValueError('Experimental fragment has no unique exact target sequence match')
    return {position:start+position-first+1 for position in range(first,last+1)}


def pdb_atoms(raw, record=b'ATOM  '):
    for line in raw.splitlines():
        if not line.startswith(record) or line[16:17] not in (b' ', b'A'):
            continue
        if line[76:78].strip() in (b'H', b'D'):
            continue
        xyz = tuple(float(line[i:i+8]) for i in (30, 38, 46))
        if not all(math.isfinite(v) for v in xyz):
            raise ValueError('Nonfinite site atom coordinates')
        yield (line[21:22].decode(), line[22:27].strip().decode(),
               line[17:20].decode(), xyz)


def experimental_contacts(raw, ligand, chains, cutoff=4.0):
    """Intersect ligand-contact residue identities across equivalent crystal chains."""
    atoms = list(pdb_atoms(raw))
    ligands = list(pdb_atoms(raw, b'HETATM'))
    sets = []
    for chain in chains:
        points = [xyz for c, _, name, xyz in ligands if c == chain and name == ligand]
        hits = {(number, name) for c, number, name, xyz in atoms
                if c == chain and any(math.dist(xyz, point) <= cutoff for point in points)}
        if not hits:
            raise ValueError(f'No experimental {ligand} contacts on chain {chain}')
        sets.append(hits)
    return set.intersection(*sets)


def site_coordinates(raw, residues):
    keys = {(r['chain'], str(r['number']), r['name']) for r in residues}
    if not keys or len(keys) != len(residues):
        raise ValueError('Empty or duplicate binding-site residues')
    found = {}
    for chain, number, name, xyz in pdb_atoms(raw):
        key = (chain, number, name)
        if key in keys:
            found.setdefault(key, []).append(xyz)
    missing = keys - found.keys()
    if missing:
        raise ValueError(f'Site chain, number or residue identity mismatch: {sorted(missing)}')
    return [xyz for points in found.values() for xyz in points]


def validate_site(root, site, receptor_raw):
    if digest(receptor_raw) != site['receptor_sha256']:
        raise ValueError('Binding site is pinned to a different receptor version')
    checked_file(root, site['source']['reference'])
    if site.get('mapping_evidence'):
        import json
        _, raw = checked_file(root,site['mapping_evidence'])
        evidence = json.loads(raw)
        if (evidence.get('receptor_sha256') != site['receptor_sha256']
            or evidence.get('reference_sha256') != site['source']['reference']['sha256']
            or evidence.get('residues') != site['residues']):
            raise ValueError('Experimental site mapping evidence does not match the pinned site')
    if not site.get('binding_object') or not site.get('hypothesis'):
        raise ValueError('Binding site requires a binding object and scoped hypothesis')
    radius = site['radius_A']
    if type(radius) not in (int, float) or not math.isfinite(radius) or not 0 < radius <= 50:
        raise ValueError('Invalid site sampling radius')
    site_coordinates(receptor_raw, site['residues'])


def select_site_centers(work, site):
    work = Path(work)
    atoms = site_coordinates((work/'lightdock_receptor.pdb').read_bytes(), site['residues'])
    centers = [tuple(float(row[i:i+8]) for i in (30, 38, 46))
               for row in (work/'init/swarm_centers.pdb').read_text().splitlines()
               if row.startswith(('ATOM  ', 'HETATM'))]
    selected = [i for i, center in enumerate(centers)
                if any(math.dist(center, atom) <= site['radius_A'] for atom in atoms)]
    if not selected or len(selected) == len(centers):
        raise ValueError('Binding site produced no usable local subset')
    return selected


def coverage_complete(run):
    """A completed protocol must account for every planned center and score."""
    total = run.get('generated_swarms', 0)
    count = run.get('completed_swarms')
    if run.get('search_scope') == SITE_GUIDED:
        planned = run.get('selected_swarms', [])
        valid = (run.get('site_sha256') and run.get('region_complete') is True
                 and run.get('all_surface_complete') is False
                 and 0 < len(planned) < total
                 and len(set(planned)) == len(planned)
                 and all(type(i) is int and 0 <= i < total for i in planned)
                 and sorted(run.get('completed_swarm_ids', [])) == sorted(planned)
                 and count == len(planned))
    else:
        valid = run.get('all_surface_complete') is True and count == total and total > 0
    return bool(valid and run.get('terminal_score_count') == count * run.get('glowworms', 200))
