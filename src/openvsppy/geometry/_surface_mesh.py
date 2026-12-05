"""Independent ASCII STL topology and bounded numerical seam normalization."""
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def _read_ascii_stl(stl_path, max_triangles=None):
    """Parse native ASCII STL without welding, repair or region-name rewriting."""
    triangles, names = [], []
    with Path(stl_path).open('r', encoding='utf-8') as stream:
        lines = ((n, line.strip()) for n, line in enumerate(stream, 1) if line.strip())

        def take():
            try:
                return next(lines)
            except StopIteration:
                raise ValueError('Unexpected end of STL.') from None

        def expect(text):
            n, line = take()
            if line != text:
                raise ValueError(f'STL line {n}: expected {text!r}, got {line!r}')

        def vector(line, prefix, n):
            parts = line.split()
            if parts[:len(prefix)] != prefix or len(parts) != len(prefix) + 3:
                raise ValueError(f'STL line {n}: invalid vector.')
            values = [float(x) for x in parts[len(prefix):]]
            if not all(math.isfinite(x) for x in values):
                raise ValueError(f'STL line {n}: nonfinite coordinate or normal.')
            return values

        for n, line in lines:
            parts = line.split(maxsplit=1)
            if parts[0] != 'solid':
                raise ValueError(f'STL line {n}: expected solid.')
            region = parts[1] if len(parts) == 2 else ''
            while True:
                n, line = take()
                parts = line.split(maxsplit=1)
                if parts[0] == 'endsolid':
                    end_name = parts[1] if len(parts) == 2 else ''
                    if end_name != region:
                        raise ValueError(f'STL line {n}: solid name mismatch.')
                    break
                vector(line, ['facet', 'normal'], n)
                expect('outer loop')
                triangle = []
                for _ in range(3):
                    n, line = take()
                    triangle.append(vector(line, ['vertex'], n))
                expect('endloop')
                expect('endfacet')
                if max_triangles is not None and len(triangles) >= max_triangles:
                    raise ValueError(f"STL triangle count exceeds limit {max_triangles:,}.")
                triangles.append(triangle)
                names.append(region)
    if not triangles:
        raise ValueError('STL contains no triangles.')
    return np.asarray(triangles, dtype=float), np.asarray(names, dtype=str)


def _analyze_surface_mesh(triangles, region_names):
    """Compute exact-coordinate topology and geometric statistics, no repair."""
    tri = np.asarray(triangles, dtype=float)
    names = np.asarray(region_names, dtype=str)
    if tri.ndim != 3 or tri.shape[1:] != (3, 3) or not len(tri) or names.shape != (len(tri),):
        raise ValueError('Expected nonempty (N,3,3) triangles and N region names.')
    if not np.isfinite(tri).all():
        raise ValueError('Nonfinite STL coordinates.')
    vertices, inverse = np.unique(tri.reshape(-1, 3), axis=0, return_inverse=True)
    faces = inverse.reshape(-1, 3)
    directed = faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2)
    edges, edge_ids, counts = np.unique(np.sort(directed, axis=1), axis=0, return_inverse=True, return_counts=True)
    edge_ids = edge_ids.reshape(-1)
    direction = np.where(directed[:, 0] < directed[:, 1], 1, -1)
    balance = np.bincount(edge_ids, weights=direction, minlength=len(edges))
    boundary = int(np.count_nonzero(counts == 1))
    nonmanifold = int(np.count_nonzero(counts > 2))
    orientation = int(np.count_nonzero((counts == 2) & (balance != 0)))
    duplicates = len(faces) - len(np.unique(np.sort(faces, axis=1), axis=0))
    lengths = np.linalg.norm(np.roll(tri, -1, axis=1) - tri, axis=2)
    areas = .5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
    den = np.sum(lengths**2, axis=1)
    quality = np.clip(np.divide(4 * np.sqrt(3) * areas, den, out=np.zeros_like(areas), where=den > 0), 0, 1)
    degenerate = int(np.count_nonzero((areas == 0) | (lengths == 0).any(axis=1)))
    # Face connectivity through shared edges, not merely a common vertex.
    order = np.argsort(edge_ids, kind='stable')
    starts = np.cumsum(counts) - counts
    sorted_faces = order // 3
    first = np.repeat(sorted_faces[starts], counts)
    graph = coo_matrix((np.ones(len(first), dtype=np.int8), (first, sorted_faces)), shape=(len(tri), len(tri)))
    components, labels = connected_components(graph.tocsr(), directed=False)
    # For a closed edge-manifold, each vertex link must be a single cycle.
    # Connect face corners across each shared edge to detect pinched vertices.
    nonmanifold_vertices = 0
    if not (boundary or nonmanifold or degenerate or duplicates):
        pair = order.reshape(-1, 2)
        f0, f1 = pair[:, 0] // 3, pair[:, 1] // 3
        u, v = edges.T
        corner_pairs = []
        for endpoint in (u, v):
            c0 = 3*f0 + np.argmax(faces[f0] == endpoint[:, None], axis=1)
            c1 = 3*f1 + np.argmax(faces[f1] == endpoint[:, None], axis=1)
            corner_pairs.append((c0, c1))
        a, b = np.concatenate([p[0] for p in corner_pairs]), np.concatenate([p[1] for p in corner_pairs])
        link_graph = coo_matrix((np.ones(len(a), dtype=np.int8), (a, b)), shape=(3*len(tri), 3*len(tri)))
        _, link_labels = connected_components(link_graph.tocsr(), directed=False)
        vertex_links = np.unique(np.column_stack((faces.ravel(), link_labels)), axis=0)
        nonmanifold_vertices = int(np.count_nonzero(np.bincount(vertex_links[:, 0], minlength=len(vertices)) > 1))
    lower, upper = vertices.min(axis=0), vertices.max(axis=0)
    shifted = tri - (lower + (upper - lower)/2)
    volume_terms = np.einsum('ij,ij->i', shifted[:, 0], np.cross(shifted[:, 1], shifted[:, 2])) / 6
    volumes = np.bincount(labels, weights=volume_terms, minlength=components)
    # Interior angles from the cosine rule; degenerate triangles report zero quality.
    a, b, c = lengths.T
    angles = []
    for x, y, z in [(a,b,c), (b,c,a), (c,a,b)]:
        denom = 2*y*z
        cosine = np.divide(y*y+z*z-x*x, denom, out=np.ones_like(x), where=denom > 0)
        angles.append(np.degrees(np.arccos(np.clip(cosine, -1, 1))))
    min_angle = np.min(angles, axis=0)
    if not all(np.isfinite(x).all() for x in (lengths, areas, quality, volumes, min_angle)):
        raise ValueError('Nonfinite geometric metrics.')
    regions = []
    # Group once rather than scanning all triangles for every region.
    for name, indices in pd.Series(names).groupby(names, sort=False).indices.items():
        idx = np.asarray(indices)
        l, q = lengths[idx], quality[idx]
        regions.append(dict(Region_Name=name, Num_Tris=len(idx), Area=float(areas[idx].sum()),
                            Min_Edge_Len=float(l.min()), Median_Edge_Len=float(np.median(l)),
                            Max_Edge_Len=float(l.max()), Min_Quality=float(q.min()), Median_Quality=float(np.median(q))))

    def stats(values):
        return dict(zip(('Min', 'P05', 'Median', 'P95', 'Max'), map(float, np.percentile(values, [0, 5, 50, 95, 100]))))

    return pd.DataFrame(regions), dict(
        Num_Regions=len(regions), Num_Tris=len(tri), Num_Vertices=len(vertices), Num_Edges=len(edges),
        Num_Boundary_Edges=boundary, Num_NonManifold_Edges=nonmanifold,
        Num_NonManifold_Vertices=nonmanifold_vertices,
        Vertex_Manifold_Checked=not bool(boundary or nonmanifold or degenerate or duplicates),
        Num_Degenerate_Tris=degenerate, Num_Duplicate_Tris=duplicates,
        Num_Orientation_Errors=orientation, Num_Connected_Components=int(components),
        Watertight=not bool(boundary or nonmanifold or nonmanifold_vertices or degenerate or duplicates),
        Orientation_Consistent=not bool(orientation or nonmanifold),
        Self_Intersection_Checked=False, OML_Deviation_Checked=False,
        Total_Area=float(areas.sum()), Signed_Volume=float(volumes.sum()),
        Component_Signed_Volumes=volumes.tolist(), BBox_Min=lower.tolist(), BBox_Max=upper.tolist(),
        Edge_Length_Statistics=stats(lengths), Triangle_Area_Statistics=stats(areas),
        Triangle_Quality_Statistics=stats(quality), Minimum_Angle_Statistics=stats(min_angle),
    )




# Only the CompGeom export path opts into this operation. The exact analyzer
# above and its CFD Mesh callers retain their original semantics.
_VERTEX_MERGE_RELATIVE_TOLERANCE = 1e-12
_MESH_DEFECTS = ('Num_Boundary_Edges', 'Num_NonManifold_Edges',
                 'Num_NonManifold_Vertices', 'Num_Degenerate_Tris',
                 'Num_Duplicate_Tris', 'Num_Orientation_Errors')


def _normalize_boundary_vertices(triangles, raw):
    """Return candidate coordinates and diagnostics; never modify the input.

    Only exact open-boundary vertices may be identified. Nearby groups must
    be disjoint cliques of diameter <= tolerance. Use an existing vertex as
    representative (lexicographic minimum), not an average. Refuse ambiguous
    chains, dense neighborhoods and merges that collapse a triangle.
    The caller must independently check the final topology before publication.
    """
    tri = np.asarray(triangles, dtype=float)
    tol = float(np.linalg.norm(np.ptp(tri.reshape(-1, 3), axis=0))
                * _VERTEX_MERGE_RELATIVE_TOLERANCE)
    info = dict(Vertex_Merge_Relative_Tolerance=_VERTEX_MERGE_RELATIVE_TOLERANCE,
                Vertex_Merge_Tolerance=tol, Num_Merged_Vertices=0,
                Num_Vertex_Merge_Groups=0, Max_Vertex_Displacement=0.,
                Vertex_Merge_Groups=[], Vertex_Merge_Status='NOT_NEEDED')
    if not raw['Num_Boundary_Edges']:
        return tri, info
    info['Vertex_Merge_Status'] = 'REJECTED'
    if any(raw[k] for k in _MESH_DEFECTS[1:]) or not math.isfinite(tol) or tol <= 0:
        info['Vertex_Merge_Reason'] = 'Other raw mesh defects or invalid scale.'
        return tri, info
    vertices, inverse = np.unique(tri.reshape(-1, 3), axis=0, return_inverse=True)
    faces = inverse.reshape(-1, 3)
    edges, counts = np.unique(np.sort(faces[:, [[0,1],[1,2],[2,0]]].reshape(-1,2), axis=1),
                              axis=0, return_counts=True)
    boundary_ids = np.unique(edges[counts == 1])
    points = vertices[boundary_ids]
    tree = cKDTree(points)
    # Limit pathological neighborhoods before allocating pair arrays.
    if np.any(tree.query_ball_point(points, tol, return_length=True) > 16):
        info['Vertex_Merge_Reason'] = 'Dense boundary neighborhood (more than 16 vertices).'
        return tri, info
    pairs = tree.query_pairs(tol, output_type='ndarray')
    if not len(pairs):
        info['Vertex_Merge_Reason'] = 'No boundary vertices within numerical tolerance.'
        return tri, info
    graph = coo_matrix((np.ones(len(pairs)), (pairs[:,0], pairs[:,1])),
                       shape=(len(points), len(points)))
    _, labels = connected_components(graph.tocsr(), directed=False)
    representative = np.arange(len(vertices))
    groups = []
    # Iterate only non-singleton groups, in deterministic vertex order.
    order = np.argsort(labels, kind="stable")
    counts = np.bincount(labels)
    starts = np.cumsum(counts) - counts
    for label in np.flatnonzero(counts > 1):
        ids = boundary_ids[order[starts[label]:starts[label]+counts[label]]]
        xyz = vertices[ids]
        if np.any(np.linalg.norm(xyz[:,None,:] - xyz[None,:,:], axis=2) > tol):
            info['Vertex_Merge_Reason'] = 'Ambiguous transitive group exceeds tolerance diameter.'
            return tri, info
        representative[ids] = ids[0]
        groups.append(dict(Representative=xyz[0].tolist(),
                           Original_Vertices=xyz.tolist(),
                           Max_Displacement=float(np.linalg.norm(xyz-xyz[0], axis=1).max())))
    new_faces = representative[faces]
    if np.any(np.diff(np.sort(new_faces, axis=1), axis=1) == 0):
        info['Vertex_Merge_Reason'] = 'Would collapse an existing triangle.'
        return tri, info
    candidate = vertices[new_faces]
    old_cross = np.cross(tri[:,1]-tri[:,0], tri[:,2]-tri[:,0])
    new_cross = np.cross(candidate[:,1]-candidate[:,0], candidate[:,2]-candidate[:,0])
    changed = np.any(candidate != tri, axis=(1,2))
    if np.any(np.einsum('ij,ij->i', old_cross[changed], new_cross[changed]) <= 0):
        info['Vertex_Merge_Reason'] = 'Would reverse or collapse a facet.'
        return tri, info
    info.update(Vertex_Merge_Status='CANDIDATE',
                Num_Merged_Vertices=int(np.count_nonzero(representative != np.arange(len(vertices)))),
                Num_Vertex_Merge_Groups=len(groups),
                Max_Vertex_Displacement=max(g['Max_Displacement'] for g in groups),
                Vertex_Merge_Groups=groups)
    return candidate, info


def _write_normalized_ascii_stl(path, triangles, names):
    """Write in original facet/region order, using round-trip double precision.

    Recalculate normals from the emitted vertices; do not change face winding.
    """
    tri = np.asarray(triangles, dtype=float)
    normals = np.cross(tri[:,1]-tri[:,0], tri[:,2]-tri[:,0])
    normals /= np.linalg.norm(normals, axis=1)[:,None]
    def xyz(p):
        return ' '.join(format(float(v), '.17g') for v in p)
    with Path(path).open('x', encoding='utf-8', newline='\n') as stream:
        region = None
        for face, normal, name in zip(tri, normals, names):
            if name != region:
                if region is not None:
                    stream.write(f'endsolid {region}\n')
                region = name
                stream.write(f'solid {region}\n')
            stream.write(f'  facet normal {xyz(normal)}\n    outer loop\n')
            for vertex in face:
                stream.write(f'      vertex {xyz(vertex)}\n')
            stream.write('    endloop\n  endfacet\n')
        stream.write(f'endsolid {region}\n')


def _prepare_exported_stl(raw_path, final_path, max_triangles, *, trim):
    """Exact check, optional bounded seam normalization, exact re-read check.

    On refusal return raw diagnostics (and hence fail the original gate).
    Never silently accept a topology that is only closed under a tolerance.
    """
    triangles, names = _read_ascii_stl(raw_path, max_triangles)
    regions, raw = _analyze_surface_mesh(triangles, names)
    final = raw
    selected = Path(raw_path)
    info = dict(Vertex_Merge_Status='DISABLED', Num_Merged_Vertices=0,
                Num_Vertex_Merge_Groups=0, Max_Vertex_Displacement=0.,
                Vertex_Merge_Groups=[], Vertex_Merge_Relative_Tolerance=None,
                Vertex_Merge_Tolerance=None)
    if trim:
        candidate, info = _normalize_boundary_vertices(triangles, raw)
        if info['Vertex_Merge_Status'] == 'CANDIDATE':
            candidate_regions, candidate_stats = _analyze_surface_mesh(candidate, names)
            # A candidate is accepted only if all original exact quality gates
            # pass and geometry statistics remain essentially unchanged.
            area_delta = abs(candidate_stats['Total_Area']-raw['Total_Area'])
            volume_delta = abs(candidate_stats['Signed_Volume']-raw['Signed_Volume'])
            if (any(candidate_stats[k] for k in _MESH_DEFECTS) or
                not candidate_stats['Vertex_Manifold_Checked'] or
                area_delta > 1e-9 * raw['Total_Area'] or
                volume_delta > 1e-9 * max(abs(raw['Signed_Volume']), np.finfo(float).tiny)):
                info.update(Vertex_Merge_Status='REJECTED',
                            Vertex_Merge_Reason='Candidate failed exact topology or area/volume check.',
                            Candidate_Topology={k:candidate_stats[k] for k in _MESH_DEFECTS})
            else:
                _write_normalized_ascii_stl(final_path, candidate, names)
                reread, reread_names = _read_ascii_stl(final_path, max_triangles)
                if not np.array_equal(candidate, reread) or not np.array_equal(names, reread_names):
                    raise RuntimeError('Normalized STL round-trip changed coordinates or regions.')
                regions, final = _analyze_surface_mesh(reread, reread_names)
                if any(final[k] for k in _MESH_DEFECTS) or not final['Vertex_Manifold_Checked']:
                    raise RuntimeError('Normalized STL failed exact topology after re-read.')
                selected = Path(final_path)
                info['Vertex_Merge_Status'] = 'APPLIED'
    if info['Vertex_Merge_Status'] != 'APPLIED':
        # Candidate statistics are not claimed as actual output changes.
        if info['Num_Merged_Vertices']:
            info['Rejected_Candidate_Groups'] = info['Vertex_Merge_Groups']
        info.update(Num_Merged_Vertices=0, Num_Vertex_Merge_Groups=0,
                    Max_Vertex_Displacement=0., Vertex_Merge_Groups=[])
    final = dict(final)
    chi = final['Num_Vertices']-final['Num_Edges']+final['Num_Tris']
    genus = None
    if (final['Watertight'] and final['Orientation_Consistent'] and
        final['Vertex_Manifold_Checked'] and final['Num_Connected_Components']==1 and
        chi <= 2 and (2-chi)%2 == 0):
        genus = (2-chi)//2
    final.update(info, Raw_Topology=raw, Raw_Num_Vertices=raw['Num_Vertices'],
                 Raw_Num_Boundary_Edges=raw['Num_Boundary_Edges'],
                 Raw_Num_Tris=raw['Num_Tris'], Euler_Characteristic=chi, Genus=genus,
                 Vertex_Merge_Area_Difference=final['Total_Area']-raw['Total_Area'],
                 Vertex_Merge_Volume_Difference=final['Signed_Volume']-raw['Signed_Volume'])
    return regions, final, selected
