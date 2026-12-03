"""Create an STL with an unchanged exterior and one or more enclosed cavities."""

import argparse
from collections import namedtuple
import json
import math
from pathlib import Path
import shutil
import struct
import sys
import tempfile

import bmesh
import bpy
from mathutils import Vector
from mathutils.bvhtree import BVHTree
import numpy as np


STL_RECORD = np.dtype([("normal", "<f4", 3), ("coords", "<f4", (3, 3)), ("attribute", "<u2")])
GRID_LIMIT = 12_000_000
MeshArrays = namedtuple("MeshArrays", "vertices faces")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def positive_mm(value):
    number = float(value)
    if not math.isfinite(number) or number <= 0:
        raise argparse.ArgumentTypeError("expected a finite positive measurement in millimeters")
    return number


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="closed STL, with coordinates in mm")
    parser.add_argument("--thickness-mm", required=True, type=positive_mm, help="nominal shell thickness")
    parser.add_argument("--output-dir", type=Path, help="output directory, defaults to the input directory")
    parser.add_argument("--name", help="output file stem, defaults to INPUT-hollow-THICKNESSmm")
    parser.add_argument("--preview", action="store_true", help="also write a PNG with two measured sections")
    parser.add_argument("--grid-mm", type=positive_mm, help="override the inner-wall sampling step")
    parser.add_argument("--packages-dir", type=Path, help="directory of packages for this Blender Python")
    return parser.parse_args(sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else [])


def read_binary_stl(path):
    """Recognize binary files by record count, including headers beginning with 'solid'."""
    payload = path.read_bytes()
    if len(payload) >= 84:
        count, = struct.unpack_from("<I", payload, 80)
        if len(payload) == 84 + count * STL_RECORD.itemsize:
            return payload[84:], count
    return None, None


def mesh_arrays(mesh):
    vertices = np.empty(len(mesh.vertices) * 3, dtype=np.float32)
    faces = np.empty(len(mesh.polygons) * 3, dtype=np.int32)
    mesh.vertices.foreach_get("co", vertices)
    mesh.polygons.foreach_get("vertices", faces)
    return MeshArrays(vertices.reshape(-1, 3), faces.reshape(-1, 3))


def mesh_object(path):
    bpy.ops.wm.stl_import(
        filepath=str(path), global_scale=1.0, use_scene_unit=False, use_mesh_validate=False
    )
    obj = bpy.context.object
    require(obj is not None and obj.type == "MESH", f"Blender could not import {path.name}.")
    return obj


def _fmt_coords(points, limit=10):
    shown = [f"({p[0]:.2f}, {p[1]:.2f}, {p[2]:.2f})" for p in points[:limit]]
    suffix = ", ..." if len(points) > limit else ""
    return "[" + ", ".join(shown) + suffix + "]"


def check_topology(mesh, label):
    require(len(mesh.faces) > 0, f"{label} has no triangles.")
    bad_edges = [e for e in mesh.edges if not (e.is_manifold and e.is_contiguous)]
    if bad_edges:
        mids = [(e.verts[0].co + e.verts[1].co) * 0.5 for e in bad_edges[:10]]
        raise ValueError(
            f"{label} has {len(bad_edges)} open, non-manifold, or inconsistently wound edges. "
            f"Sample coords (mm): {_fmt_coords(mids)}."
        )
    bad_verts = [v for v in mesh.verts if not v.is_manifold]
    if bad_verts:
        coords = [v.co for v in bad_verts[:10]]
        raise ValueError(
            f"{label} has {len(bad_verts)} non-manifold vertices. "
            f"Sample coords (mm): {_fmt_coords(coords)}."
        )
    degen_faces = [f for f in mesh.faces if f.calc_area() <= 0]
    if degen_faces:
        centers = [f.calc_center_median() for f in degen_faces[:10]]
        raise ValueError(
            f"{label} has {len(degen_faces)} degenerate triangles. "
            f"Sample coords (mm): {_fmt_coords(centers)}."
        )


def face_components(mesh):
    mesh.faces.index_update()
    for face in mesh.faces:
        face.tag = False
    components = []
    for seed in mesh.faces:
        if seed.tag:
            continue
        queue = [seed]
        seed.tag = True
        for face in queue:
            for edge in face.edges:
                for neighbor in edge.link_faces:
                    if not neighbor.tag:
                        neighbor.tag = True
                        queue.append(neighbor)
        components.append(np.fromiter((f.index for f in queue), dtype=np.int32))
    return components


def array_volume(triangles):
    origin = triangles[0, 0].astype(np.float64)
    a, b, c = (triangles.astype(np.float64) - origin).transpose(1, 0, 2)
    return np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6


def check_outer(tree, faces, vertices):
    pair_count = 0
    affected = set()
    sample_centers = []
    for left, right in tree.overlap(tree):
        if left >= right:
            continue
        a, b = faces[left], faces[right]
        if all(v != w for v in a for w in b):
            pair_count += 1
            if left not in affected and len(sample_centers) < 10:
                sample_centers.append(vertices[a].mean(axis=0))
            affected.add(left)
            affected.add(right)
    if pair_count:
        raise ValueError(
            f"The input exterior has {pair_count} intersecting triangle pairs ({len(affected)} faces). "
            f"Sample coords (mm): {_fmt_coords(sample_centers)}. Use a repaired STL."
        )


def grid_axes(lower, upper, thickness, requested_step):
    spans = upper - lower
    require(float(spans.min()) > 2 * thickness,
            f"The model is too thin for a {thickness:g} mm wall: its smallest extent is "
            f"{spans.min():.3f} mm and a cavity needs more than {2 * thickness:g} mm.")
    step = requested_step or thickness * 0.15
    require(step <= thickness / 3, "Use a sampling step of at most one third of the requested wall thickness.")

    def count_at(spacing):
        return math.prod(math.ceil(float(span) / spacing) + 4 for span in spans)

    if requested_step is None:
        while count_at(step) > GRID_LIMIT and step < thickness / 3:
            step = min(step * 1.15, thickness / 3)
    require(count_at(step) <= GRID_LIMIT,
            "The sampling grid is too large for this wall thickness and model size. "
            "Increase the sampling step or use a thicker wall.")
    origin = lower - step + step * np.array([0.139, 0.689 / 3, 0.371 / 3])
    axes = [np.arange(start, end + 2 * step, step) for start, end in zip(origin, upper)]
    return axes, origin, step


def column_crossings(tree, x, y, start, end, epsilon):
    crossings = []
    while start < end:
        location, _, face, _ = tree.ray_cast((x, y, start), (0, 0, 1), end - start)
        if face is None:
            break
        crossings.append(location.z)
        start = max(start, location.z) + epsilon
    return crossings


def filter_noise_cavities(vertices, faces, min_volume_mm3=50.0, min_span_mm=8.0):
    """Drop tiny single-voxel marching-cubes micro-bubbles while keeping all meaningful cavities."""
    temp_mesh = bpy.data.meshes.new("Cavity noise filter")
    temp_mesh.from_pydata(vertices.tolist(), [], faces.tolist())
    bm = bmesh.new()
    bm.from_mesh(temp_mesh)
    try:
        components = face_components(bm)
    finally:
        bm.free()
        bpy.data.meshes.remove(temp_mesh)

    records = []
    for indices in components:
        comp_faces = faces[indices]
        vol = array_volume(vertices[comp_faces])
        if vol > 0:
            comp_faces = comp_faces[:, ::-1]
        span = float(np.ptp(vertices[np.unique(comp_faces)], axis=0).max())
        records.append((abs(vol), span, comp_faces))

    kept = [cf for abs_vol, span, cf in records if abs_vol >= min_volume_mm3 or span >= min_span_mm]
    if not kept and records:
        kept = [max(records, key=lambda item: item[0])[2]]
    dropped = len(records) - len(kept)
    if dropped:
        print(
            f"Filtered {dropped} tiny noise cavity shell(s) (<{min_volume_mm3:g} mm^3 and <{min_span_mm:g} mm).",
            flush=True,
        )
    combined = np.concatenate(kept, axis=0)
    used_idx, inverse = np.unique(combined, return_inverse=True)
    return vertices[used_idx], inverse.reshape(-1, 3)


def cavity_mesh(tree, outer_points, thickness, requested_step, marching_cubes):
    lower = outer_points.min(0).astype(np.float64)
    upper = outer_points.max(0).astype(np.float64)
    axes, origin, step = grid_axes(lower, upper, thickness, requested_step)
    band = min(step * 8 / 3, thickness * 0.9)
    xs, ys, zs = [values.tolist() for values in axes]
    values = np.full(tuple(map(len, axes)), -band, dtype=np.float32)
    ray_bottom, ray_top = lower[2] - 4 * step, upper[2] + 4 * step
    z_precision = float(np.spacing(np.float32(max(abs(ray_bottom), abs(ray_top)))))
    ray_offset = max(step * 0.001, z_precision * 2)
    z_margin = thickness - band
    print(f"Sampling {values.shape} at {step:.4g} mm for a {thickness:g} mm wall.", flush=True)
    for i, x in enumerate(xs):
        for j, y in enumerate(ys):
            hits = column_crossings(tree, x, y, ray_bottom, ray_top, ray_offset)
            if len(hits) % 2:
                for dx, dy in [(0.0037, -0.0043), (-0.0123, 0.0103)]:
                    hits = column_crossings(tree, x + dx * step, y + dy * step,
                                            ray_bottom, ray_top, ray_offset)
                    if len(hits) % 2 == 0:
                        break
            require(len(hits) % 2 == 0,
                    f"Unable to classify the inside of the input near X={x:.4g}, Y={y:.4g}.")
            for z_lo, z_hi in zip(hits[::2], hits[1::2]):
                lo = max(0, math.ceil((z_lo + z_margin - origin[2]) / step))
                hi = min(len(zs) - 1, math.floor((z_hi - z_margin - origin[2]) / step))
                for k in range(lo, hi + 1):
                    _, _, _, distance = tree.find_nearest((x, y, zs[k]), thickness + band)
                    values[i, j, k] = band if distance is None else max(-band, distance - thickness)
    require(values.max() > 0,
            f"No printable cavity was resolved at {thickness:g} mm wall thickness. "
            "Use a thinner wall or a finer sampling step.")
    vertices, faces, _, _ = marching_cubes(
        values, level=0, spacing=(step, step, step), allow_degenerate=False
    )
    vertices = (vertices + origin).astype(np.float32)
    vertices, faces = filter_noise_cavities(vertices, faces)
    return MeshArrays(vertices, faces), step


def canonical_triangles(triangles):
    """Order triangles independently of face order and cyclic vertex rotation."""
    indices = np.lexsort(triangles.transpose(2, 0, 1)[::-1], axis=1)
    rotations = (indices[:, :1] + np.arange(3)[None, :]) % 3
    flat = np.take_along_axis(triangles, rotations[..., None], axis=1).reshape(-1, 9)
    return flat[np.lexsort(flat.T[::-1])]


def write_stl(path, binary_records, outer_triangles, inner_triangles):
    def facet_records(triangles):
        records = np.zeros(len(triangles), dtype=STL_RECORD)
        records["coords"] = triangles
        a, b, c = triangles.astype(np.float64).transpose(1, 0, 2)
        normals = np.cross(b - a, c - a)
        lengths = np.linalg.norm(normals, axis=1)
        require(np.all(lengths > 0), "A triangle degenerated at STL precision. Try a different sampling step.")
        records["normal"] = normals / lengths[:, None]
        return records.tobytes()

    if binary_records is None:
        binary_records = facet_records(outer_triangles)
    with path.open("wb") as stream:
        stream.write(b"Blender 3D Print Hollow".ljust(80, b"\0"))
        stream.write(struct.pack("<I", len(outer_triangles) + len(inner_triangles)))
        stream.write(binary_records)
        stream.write(facet_records(inner_triangles))


def save_blend(path, obj, outer, inner, thickness):
    points = np.concatenate((outer.vertices, inner.vertices))
    faces = np.concatenate((outer.faces, inner.faces + len(outer.vertices)))
    old_mesh = obj.data
    mesh = bpy.data.meshes.new("Exterior and inward-facing cavity")
    mesh.from_pydata(points.tolist(), [], faces.tolist())
    mesh.update()
    obj.data = mesh
    bpy.data.meshes.remove(old_mesh)
    for name, color in [("Original exterior", (0.61, 0.39, 0.20)), ("Cavity wall", (0.33, 0.46, 0.54))]:
        material = bpy.data.materials.new(name)
        material.diffuse_color = (*color, 1.0)
        mesh.materials.append(material)
    material_ids = np.zeros(len(faces), dtype=np.int32)
    material_ids[len(outer.faces):] = 1
    mesh.polygons.foreach_set("material_index", material_ids)
    obj["Nominal wall thickness (mm)"] = thickness
    units = bpy.context.scene.unit_settings
    units.system = "METRIC"
    units.length_unit = "MILLIMETERS"
    units.scale_length = 0.001

    lower, upper = outer.vertices.min(0), outer.vertices.max(0)
    span = float(np.max(upper - lower))
    center = Vector((lower.astype(np.float64) + upper) / 2)
    view = Vector((0.25, -0.8, 0.65)).to_track_quat("Z", "Y")
    for screen in bpy.data.screens:
        for area in screen.areas:
            if area.type != "VIEW_3D":
                continue
            space = area.spaces.active
            space.clip_start = max(0.001, span * 0.0001)
            space.clip_end = max(1000, span * 20)
            space.overlay.show_floor = False
            space.overlay.show_axis_x = False
            space.overlay.show_axis_y = False
            space.shading.color_type = "MATERIAL"
            space.region_3d.view_location = center
            space.region_3d.view_distance = span * 1.4
            space.region_3d.view_rotation = view
            space.region_3d.view_perspective = "ORTHO"
    bpy.ops.wm.save_as_mainfile(filepath=str(path), relative_remap=False)


def verify_geometry(outer_tree, inner, outer_span_z, step, thickness):
    mesh = bpy.data.meshes.new("Cavity validation")
    mesh.from_pydata(inner.vertices.tolist(), [], inner.faces.tolist())
    bm = bmesh.new()
    bm.from_mesh(mesh)
    try:
        check_topology(bm, "The cavity wall")
        cavity_tree = BVHTree.FromBMesh(bm)
        require(not outer_tree.overlap(cavity_tree), "The cavity intersects the exterior.")
        components = face_components(bm)
        for indices in components:
            require(array_volume(inner.vertices[inner.faces[indices]]) < 0,
                    "An internal boundary has unexpected winding. Try a different sampling step.")
            point = inner.vertices[inner.faces[indices[0], 0]]
            ray_end = float(inner.vertices[:, 2].max()) + outer_span_z
            epsilon = max(step * 0.001, 2 * float(np.spacing(np.float32(abs(ray_end)))))
            hits = column_crossings(outer_tree, float(point[0]), float(point[1]), float(point[2]), ray_end, epsilon)
            require(len(hits) % 2 == 1, "A generated cavity is outside the original surface.")
    finally:
        bm.free()
        bpy.data.meshes.remove(mesh)

    points = np.concatenate((inner.vertices, inner.vertices[inner.faces].mean(axis=1)))
    distances = np.fromiter((outer_tree.find_nearest(point)[3] for point in points), dtype=np.float64,
                            count=len(points))
    sampled = np.percentile(distances, [0, 5, 50, 95, 100])
    require(sampled[0] >= thickness - step * 0.5 and sampled[-1] <= thickness + step * 1.25,
            f"The sampled wall thickness spans {sampled[0]:.3f} to {sampled[-1]:.3f} mm. "
            "Try a finer sampling step.")
    return sampled.tolist(), len(components)


def verify_files(stl, blend, binary_records, outer_tris, inner_tris, cavity_count):
    contents, count = read_binary_stl(stl)
    require(count == len(outer_tris) + len(inner_tris), "The STL facet count changed during export.")
    if binary_records is not None:
        require(contents[:len(binary_records)] == binary_records, "The binary STL exterior records changed.")
    original_sorted = canonical_triangles(outer_tris)
    inner_sorted = canonical_triangles(inner_tris)

    bpy.ops.wm.read_factory_settings(use_empty=True)
    stl_mesh = mesh_object(stl).data
    bm = bmesh.new()
    bm.from_mesh(stl_mesh)
    try:
        check_topology(bm, "The exported STL")
        parts = face_components(bm)
    finally:
        bm.free()
    require(len(parts) == 1 + cavity_count, "The exported STL has unexpected surface components.")
    arrays = mesh_arrays(stl_mesh)
    triangles = arrays.vertices[arrays.faces]
    exterior, cavity = [], []
    for part in parts:
        destination = exterior if array_volume(triangles[part]) > 0 else cavity
        destination.append(part)
    require(len(exterior) == 1 and len(cavity) == cavity_count, "The exported STL has unexpected winding.")
    require(np.array_equal(canonical_triangles(triangles[exterior[0]]), original_sorted),
            "The exterior changed after STL re-import.")
    require(np.array_equal(canonical_triangles(triangles[np.concatenate(cavity)]), inner_sorted),
            "The cavity changed after STL re-import.")

    bpy.ops.wm.open_mainfile(filepath=str(blend))
    objects = [obj for obj in bpy.context.scene.objects if obj.type == "MESH"]
    units = bpy.context.scene.unit_settings
    require(len(objects) == 1 and units.length_unit == "MILLIMETERS"
            and math.isclose(units.scale_length, 0.001, rel_tol=1e-6),
            "The Blender project did not reopen as a single editable millimeter-scale model.")
    mesh = objects[0].data
    material_ids = np.empty(len(mesh.polygons), dtype=np.int32)
    mesh.polygons.foreach_get("material_index", material_ids)
    arrays = mesh_arrays(mesh)
    triangles = arrays.vertices[arrays.faces]
    require(len(triangles) == count and
            np.array_equal(canonical_triangles(triangles[material_ids == 0]), original_sorted) and
            np.array_equal(canonical_triangles(triangles[material_ids == 1]), inner_sorted),
            "The Blender project geometry and verified STL do not match.")


def publish(staged_paths, final_paths):
    """Publish the complete verified set without replacing an existing file."""
    created = []
    try:
        for staged, final in zip(staged_paths, final_paths):
            with final.open("xb") as destination:
                created.append(final)
                with staged.open("rb") as source:
                    shutil.copyfileobj(source, destination)
    except BaseException:
        for path in created:
            path.unlink()
        raise


def main():
    args = parse_args()
    source = args.input.resolve(strict=True)
    require(source.is_file() and source.suffix.lower() == ".stl", "Select a closed .stl file.")
    output_dir = args.output_dir.resolve() if args.output_dir else source.parent
    stem = args.name if args.name is not None else f"{source.stem}-hollow-{args.thickness_mm:g}mm"
    require(stem.strip() and stem not in {".", ".."} and not any(c in stem for c in '<>:"/\\|?*'),
            "The output name must be a valid file stem without a directory.")
    names = [stem + ".stl", stem + ".blend"]
    if args.preview:
        names.append(stem + "-sections.png")
    paths = [output_dir / name for name in names]
    for path in paths:
        require(path.resolve() != source and not path.exists(), f"Output already exists: {path}")
    if args.packages_dir:
        sys.path.insert(0, str(args.packages_dir.resolve(strict=True)))
    try:
        from skimage.measure import marching_cubes
        if args.preview:
            sys.path.insert(0, str(Path(__file__).resolve().parent))
            from section_preview import draw_preview
    except ImportError as error:
        raise ValueError(f"Missing a compatible Blender Python dependency. See the skill setup: {error}") from error

    bpy.ops.wm.read_factory_settings(use_empty=False)
    bpy.ops.object.select_all(action="SELECT")
    bpy.ops.object.delete(use_global=False)
    obj = mesh_object(source)
    outer = mesh_arrays(obj.data)
    require(len(outer.faces) > 0 and np.isfinite(outer.vertices).all(), "The STL has no usable finite geometry.")
    outer_tris = outer.vertices[outer.faces]
    binary_records, count = read_binary_stl(source)
    if binary_records is not None:
        require(len(outer.faces) == count, "Blender discarded triangles on import. Check the source mesh.")
        original_xyz = np.frombuffer(binary_records, dtype=STL_RECORD)["coords"]
        require(np.array_equal(canonical_triangles(original_xyz), canonical_triangles(outer_tris)),
                "Blender changed the original triangle geometry on import.")
    extent = np.ptp(outer.vertices.astype(np.float64), axis=0)
    signed_outer = array_volume(outer_tris)
    require(signed_outer > 0, "The original exterior must have outward-facing triangles.")
    bm = bmesh.new()
    bm.from_mesh(obj.data)
    try:
        check_topology(bm, "The input STL")
        require(len(face_components(bm)) == 1,
                "This skill expects one connected exterior. Use a single closed solid as input.")
        tree = BVHTree.FromBMesh(bm)
        check_outer(tree, outer.faces, outer.vertices)
        inner, step = cavity_mesh(tree, outer.vertices, args.thickness_mm, args.grid_mm, marching_cubes)
        sampled, cavity_count = verify_geometry(tree, inner, extent[2], step, args.thickness_mm)
    finally:
        bm.free()

    inner_tris = inner.vertices[inner.faces]
    cavity_volume = -array_volume(inner_tris)
    require(0 < cavity_volume < signed_outer, "The result has an invalid cavity volume.")
    metrics = {
        "target_wall_mm": args.thickness_mm,
        "sample_step_mm": step,
        "extent_mm": extent.tolist(),
        "wall_mm_min_p05_median_p95_max": sampled,
        "original_volume_mm3": signed_outer,
        "shell_volume_mm3": signed_outer - cavity_volume,
        "cavity_volume_mm3": cavity_volume,
        "reduction_percent": 100 * cavity_volume / signed_outer,
        "cavities": cavity_count,
        "binary_exterior_records_preserved": binary_records is not None,
        "files": [str(path) for path in paths],
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".blender-hollow-", dir=output_dir) as temp:
        staged = [Path(temp) / name for name in names]
        write_stl(staged[0], binary_records, outer_tris, inner_tris)
        obj.name = stem
        save_blend(staged[1], obj, outer, inner, args.thickness_mm)
        verify_files(staged[0], staged[1], binary_records, outer_tris, inner_tris, cavity_count)
        if args.preview:
            draw_preview(staged[2], outer_tris, inner_tris, metrics)
        publish(staged, paths)
    print(json.dumps(metrics, ensure_ascii=True), flush=True)


if __name__ == "__main__":
    main()


