"""Mapping thresholds that had the same value in every function that defined them (lengths in
metres). Thresholds whose value differs between functions (``DIST_THRESH``,
``ARCH_THRESH``, ``BLOOM_THRESH``, ``ANG_THRESH``) stay local to those functions."""

ALPHA_RADIUS = 0.2  # alpha shape radius for path hulls
SPLICE_DIST = 0.2  # max distance between skeleton points joined when splicing skeletons
CONTIG_DIST = 0.2  # max point distance counted as contiguous overlap
DEP_THRESH = 0.3  # departure distance threshold
DEP_DIST = 0.1  # departure point spacing
BEND_THRESH = 0.9  # spatial feature bend threshold
JOINT_DIST = 3.0  # max distance between junctions considered for joint branching
LANDMARK_THRESH = 7.0  # landmark cost threshold
VAR_WIDTH = 40  # width of the medial curvature variance window (points)
