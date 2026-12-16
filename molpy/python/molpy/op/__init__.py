"""Pure numeric primitives — ``molrs::op``.

Weighted rigid superposition (Horn quaternion with a scale-free eigen-gap
test), weighted centroids, NeRF placement of a point from internal
coordinates, axis–angle rotations, rotating a point set and the dihedral
of four points. Points cross as ``(k, 3)`` float64 arrays and
rotations as ``(3, 3)`` row-major matrices. All computation is in Rust; this
module is a thin re-export of ``_core.op``.
"""

from molpy import _core

DEFAULT_GAP_TOL = _core.op.DEFAULT_GAP_TOL

Superposition = _core.op.Superposition

superpose = _core.op.superpose

centroid = _core.op.centroid

place_from_internal_coords = _core.op.place_from_internal_coords

axis_angle = _core.op.axis_angle

alignment_axis_angle = _core.op.alignment_axis_angle

rotation_axis_angle = _core.op.rotation_axis_angle

rotate = _core.op.rotate

dihedral = _core.op.dihedral

__all__ = [
    "DEFAULT_GAP_TOL",
    "Superposition",
    "alignment_axis_angle",
    "axis_angle",
    "centroid",
    "dihedral",
    "place_from_internal_coords",
    "rotate",
    "rotation_axis_angle",
    "superpose",
]
