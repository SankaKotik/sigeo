import std/[math, tables, sets]
import ../macros/[genAliases]
import ../core/[vectors, points, bounds3]
import ../surfaces/[grids]
import ./[common]


## Manifold Dual Contouring polygonizer for signed distance fields,
## built on a sparse octree.
##
## Unlike `polygonize` (marching tetrahedra on a uniform lattice), this polygonizer:
## - builds a sparse octree, subdividing space only near the surface, so flat
##   regions of the shape are covered by a few large cells (at most `4 * step`
##   wide) while curved and sharp regions are refined down to `step`;
## - places one vertex per surface cell by minimizing a quadratic error function
##   (QEF) over point-plane constraints built from Hermite data (crossing
##   positions and surface normals on the cell edges), which reproduces sharp
##   features (box corners, edges) almost exactly;
## - keeps every vertex inside its cell (cells whose minimizer falls outside are
##   subdivided further, and the vertex is clamped at the maximum depth).
##
## The octree is balanced to the 2:1 condition and every minimal lattice edge
## with a sign change generates a polygon connecting the vertices of the four
## surrounding cells ("Dual Contouring of Hermite Data", Ju, Zhou, Hu,
## SIGGRAPH 2002; "Manifold Dual Contouring", Schaefer, Ju, Warren, TVCG 2007).
##
## Known limitation: where a surface crease does not align with the lattice
## (a rotated box, twisted shapes) or two surface parts meet tangentially
## (the inner circle of a torus), the surface passes through a single cell
## face more than twice; the polygons there share edges in fours, producing
## rare non-manifold pinch points. The mesh stays closed and keeps its volume,
## but is not strictly manifold in those spots.


type
  DcSample = object
    d: Float = NaN
      ## signed distance at a lattice point; NaN means "not sampled yet"
    gradient: V3
    hasGradient: bool

  DcQef = object
    ## quadratic error function over point-plane constraints:
    ## `sum (n . (x - p))^2 = x^T A x - 2 b^T x + c`
    ata: array[3, array[3, Float]]
      ## A = sum n n^T
    atb: array[3, Float]
      ## b = sum (n n^T) p
    c: Float
      ## c = sum (n . p)^2
    massPoint: V3
      ## sum of constraint points, used to pin the solution
    ## in degenerate (rank-deficient) directions
    planes: int

  DcEigen = object
    values: array[3, Float]
    vecs: array[3, V3]
      ## orthonormal eigenvectors

  DcNode = ref object
    li, lj, lk: int
      ## min corner in the finest lattice units (integers, exact)
    level: int
    span: int
      ## cell side length in finest lattice units, `2^(deepLevel - level)`
    center: Point3
    half: Float
    children: array[8, DcNode]
      ## nil for leaves
    isLeaf: bool
    hasSurface: bool
      ## true if the cell corners change sign (only meaningful for leaves)
    vertex: Point3
      ## dual vertex (surface leaves only)
    index: int32
      ## index in the output mesh points, -1 until emitted

  DcEdge = object
    ## a lattice edge of an octree cell; `i, j, k` is its minimal endpoint
    ## in the finest lattice units, `level` determines its length
    axis: int
      ## 0 = x, 1 = y, 2 = z
    level: int
    i, j, k: int

  DcBuilder = ref object
    sdf: Sdf3
    origin: Point3
      ## min corner of the root cell
    cell: Float
      ## finest cell size (root size / 2^deepLevel)
    maxLevel: int
      ## subdivision cap for the refinement criteria
    deepLevel: int
      ## true depth of the tree (defines the finest lattice), slightly beyond
      ## `maxLevel` so that lazily split cells always have room
    gradEps: Float
      ## step for numeric gradient estimation
    errorFactor: Float
    sharpFeatures: bool
    maxCell: Float
      ## surface cells coarser than this are subdivided further
    samples: Table[(int32, int32, int32), DcSample]
    root: DcNode


const dcCellEdges: array[12, array[2, int]] = [
  [0, 1], [2, 3], [4, 5], [6, 7], # along x
  [0, 2], [1, 3], [4, 6], [5, 7], # along y
  [0, 4], [1, 5], [2, 6], [3, 7], # along z
]
  ## cell corners numbered by bits: bit 0 - x, bit 1 - y, bit 2 - z

const dcEdgeFaces: array[12, array[2, int]] = [
  [2, 4], [3, 4], [2, 5], [3, 5], # x edges lie on y and z faces
  [0, 4], [1, 4], [0, 5], [1, 5], # y edges lie on x and z faces
  [0, 2], [1, 2], [0, 3], [1, 3], # z edges lie on x and y faces
]
  ## face id = axis * 2 + side (0 = min side, 1 = max side)

const dcTransverse: array[3, array[2, int]] = [
  [1, 2], [0, 2], [0, 1],
]
  ## for an edge along axis `a`, the two transverse axes in ascending order

const dcSlotSigns: array[3, array[4, array[2, int]]] = [
  [[+1, +1], [-1, +1], [-1, -1], [+1, -1]], # x edges: slots ordered around (y, z)
  [[+1, +1], [+1, -1], [-1, -1], [-1, +1]], # y edges: slots ordered around (z, x)
  [[+1, +1], [-1, +1], [-1, -1], [+1, -1]], # z edges: slots ordered around (x, y)
]
  ## side signs of the four cells around an edge, in cyclic order such that
  ## the quad (v0, v1, v2, v3) faces along the positive edge axis


# ---------------------------------------------------------------------------
# sampling: signed distances and gradients on the dyadic lattice, all cached
# ---------------------------------------------------------------------------

proc samp(b: DcBuilder, i, j, k: int): var DcSample =
  ## returns the cached sample of the lattice point, computing the distance
  ## lazily on the first request
  result = b.samples.mgetOrPut((i.int32, j.int32, k.int32), DcSample())
  if result.d.isNaN:
    result.d = b.sdf.dist(point3(
      b.origin.x + i.Float * b.cell,
      b.origin.y + j.Float * b.cell,
      b.origin.z + k.Float * b.cell,
    ))

proc gradientAt(b: DcBuilder, i, j, k: int): V3 =
  ## normalized SDF gradient at a lattice point, estimated with central
  ## differences and cached
  let s = addr b.samp(i, j, k)
  if s.hasGradient:
    return s.gradient

  let p = point3(
    b.origin.x + i.Float * b.cell,
    b.origin.y + j.Float * b.cell,
    b.origin.z + k.Float * b.cell,
  )
  let e = b.gradEps
  var g = v3(
    (b.sdf.dist(point3(p.x + e, p.y, p.z)) - b.sdf.dist(point3(p.x - e, p.y, p.z))) / (2 * e),
    (b.sdf.dist(point3(p.x, p.y + e, p.z)) - b.sdf.dist(point3(p.x, p.y - e, p.z))) / (2 * e),
    (b.sdf.dist(point3(p.x, p.y, p.z + e)) - b.sdf.dist(point3(p.x, p.y, p.z - e))) / (2 * e),
  )
  if g.dot2 < 1e-20:
    g = v3(1, 0, 0)  # degenerate field, any direction works as a fallback
  s.gradient = g.normalize
  s.hasGradient = true
  s.gradient

proc signAt(b: DcBuilder, i, j, k: int): bool =
  ## true if the lattice point is inside the shape
  b.samp(i, j, k).d < 0


# ---------------------------------------------------------------------------
# QEF: accumulation, eigensolver, minimization
# ---------------------------------------------------------------------------

proc addPlane(q: var DcQef, n, p: V3) =
  ## adds the point-plane constraint `(n . (x - p))^2`, `n` must be unit length
  for i in 0..2:
    for l in 0..2:
      q.ata[i][l] += n[i] * n[l]
    q.atb[i] += n[i] * n.dot(p)
  q.c += n.dot(p) * n.dot(p)
  q.massPoint += p
  inc q.planes

proc errorAt(q: DcQef, x: V3): Float =
  ## value of the QEF at `x`
  var ax: array[3, Float]
  for i in 0..2:
    ax[i] = q.ata[i][0] * x.x + q.ata[i][1] * x.y + q.ata[i][2] * x.z
  x.x * ax[0] + x.y * ax[1] + x.z * ax[2] -
    2 * (q.atb[0] * x.x + q.atb[1] * x.y + q.atb[2] * x.z) + q.c

proc eigenDecompose(m: array[3, array[3, Float]]): DcEigen =
  ## eigendecomposition of a symmetric 3x3 matrix with the classic
  ## cyclic Jacobi rotations
  var
    a = [m[0][0], m[0][1], m[0][2],
         m[0][1], m[1][1], m[1][2],
         m[0][2], m[1][2], m[2][2]]
    v: array[3, array[3, Float]] = [
      [Float(1), Float(0), Float(0)],
      [Float(0), Float(1), Float(0)],
      [Float(0), Float(0), Float(1)]]

  proc at(i, l: int): var Float =
    a[i * 3 + l]

  let scale = abs(a[0]) + abs(a[4]) + abs(a[8])
  for sweep in 0..<32:
    # find the largest off-diagonal element
    var
      off = Float(0)
      p, q: int
    for i in 0..2:
      for l in i + 1..2:
        let x = abs(at(i, l))
        if x > off:
          off = x
          p = i
          q = l
    if off <= scale * 1e-15 or off == Float(0):
      break

    let
      app = at(p, p)
      aqq = at(q, q)
      apq = at(p, q)
      theta = (aqq - app) / (2 * apq)
      t = (if theta >= 0: 1.0 else: -1.0) / (abs(theta) + sqrt(theta * theta + 1))
      cs = 1 / sqrt(t * t + 1)
      sn = t * cs

    at(p, p) = app - t * apq
    at(q, q) = aqq + t * apq
    at(p, q) = 0
    at(q, p) = 0
    for r in 0..2:
      if r != p and r != q:
        let
          arp = at(r, p)
          arq = at(r, q)
        at(r, p) = cs * arp - sn * arq
        at(p, r) = at(r, p)
        at(r, q) = sn * arp + cs * arq
        at(q, r) = at(r, q)
    for r in 0..2:
      let
        vrp = v[r][p]
        vrq = v[r][q]
      v[r][p] = cs * vrp - sn * vrq
      v[r][q] = sn * vrp + cs * vrq

  for i in 0..2:
    result.values[i] = at(i, i)
    result.vecs[i] = v3(v[0][i], v[1][i], v[2][i])

proc minimize(q: DcQef, bias: V3): V3 =
  ## QEF minimizer, damped towards `bias` (the mass point) along the
  ## rank-deficient directions of the constraint matrix
  if q.planes == 0:
    return bias
  let rhs = [
    q.atb[0] - (q.ata[0][0] * bias.x + q.ata[0][1] * bias.y + q.ata[0][2] * bias.z),
    q.atb[1] - (q.ata[1][0] * bias.x + q.ata[1][1] * bias.y + q.ata[1][2] * bias.z),
    q.atb[2] - (q.ata[2][0] * bias.x + q.ata[2][1] * bias.y + q.ata[2][2] * bias.z),
  ]
  let eig = eigenDecompose(q.ata)
  var lambdaMax = max(eig.values[0], max(eig.values[1], eig.values[2]))
  if lambdaMax <= 0:
    return bias
  result = bias
  for i in 0..2:
    if eig.values[i] > lambdaMax * 1e-6:
      let w = (eig.vecs[i].x * rhs[0] + eig.vecs[i].y * rhs[1] + eig.vecs[i].z * rhs[2]) /
        eig.values[i]
      result += eig.vecs[i] * w

proc pushToPlanes(x: V3, crossings: openArray[(V3, V3)], iterations: int): V3 =
  ## iteratively projects the minimizer onto the constraint planes;
  ## sharpens corners and edges that the plain QEF smoothing rounds off
  result = x
  for it in 0..<iterations:
    for (p, n) in crossings:
      result += n * (n.dot(p) - n.dot(result))


# ---------------------------------------------------------------------------
# octree construction
# ---------------------------------------------------------------------------

proc buildCell(b: DcBuilder, li, lj, lk, level: int): DcNode =
  ## builds the octree node for the cell `[li, li + span) x ... x ...`,
  ## computing Hermite data and the dual vertex for surface leaves
  let span = 1 shl (b.deepLevel - level)
  result = DcNode(
    li: li, lj: lj, lk: lk,
    level: level, span: span,
    half: span.Float * b.cell / 2,
    isLeaf: true,
    index: -1,
  )
  result.center = point3(
    b.origin.x + (li.Float + span.Float / 2) * b.cell,
    b.origin.y + (lj.Float + span.Float / 2) * b.cell,
    b.origin.z + (lk.Float + span.Float / 2) * b.cell,
  )

  template cornerPos(c: int): Point3 = point3(
    b.origin.x + (li + (c and 1) * span).Float * b.cell,
    b.origin.y + (lj + ((c shr 1) and 1) * span).Float * b.cell,
    b.origin.z + (lk + ((c shr 2) and 1) * span).Float * b.cell,
  )

  template cornerLattice(c: int): (int, int, int) = (
    li + (c and 1) * span,
    lj + ((c shr 1) and 1) * span,
    lk + ((c shr 2) and 1) * span,
  )

  var d: array[8, Float]
  var anyIn, anyOut = false
  var minAbsD = Float(Inf)
  for c in 0..7:
    let (i, j, k) = cornerLattice(c)
    d[c] = b.samp(i, j, k).d
    if d[c] < 0: anyIn = true else: anyOut = true
    minAbsD = min(minAbsD, abs(d[c]))

  # A cell without a sign change can still contain the surface when the whole
  # shape fits inside it. By the 1-Lipschitz property of the SDF, a surface
  # point at distance 0 implies every corner is within the cell diagonal of
  # the surface, so cells whose closest corner is farther than the diagonal
  # are proven empty and can stop the recursion.
  let diagonal = result.half * 2 * 1.7320508075688772.sqrt
  let signChange = anyIn and anyOut
  if not signChange:
    if level == b.deepLevel or minAbsD > diagonal:
      return  # empty leaf, no surface can pass through this cell
    # the surface may still pass through: keep subdividing
    result.isLeaf = false
    let sub = span shr 1
    for c in 0..7:
      result.children[c] = b.buildCell(
        li + (c and 1) * sub,
        lj + ((c shr 1) and 1) * sub,
        lk + ((c shr 2) and 1) * sub,
        level + 1)
    return

  # collect Hermite data: crossings on the cell edges
  var crossings: seq[(V3, V3)]  # (position, outward normal)
  var qef = DcQef()
  var faceCrossings: array[6, int]
  for eIdx in 0..11:
    let (ca, cb) = (dcCellEdges[eIdx][0], dcCellEdges[eIdx][1])
    let inA = d[ca] < 0
    if inA == (d[cb] < 0):
      continue
    let
      (ia, ja, ka) = cornerLattice(ca)
      (ib, jb, kb) = cornerLattice(cb)
      ga = b.gradientAt(ia, ja, ka)
      gb = b.gradientAt(ib, jb, kb)
      t = d[ca] / (d[ca] - d[cb])
      p = cornerPos(ca)
    var n = ga * (1 - t) + gb * t
    if n.dot2 < 1e-20:
      n = ga  # opposing endpoint gradients, fall back to one of them
    n = n.normalize
    let pos = p + (cornerPos(cb) - p) * t
    crossings.add (pos.V3, n)
    qef.addPlane(n, pos.V3)
    inc faceCrossings[dcEdgeFaces[eIdx][0]]
    inc faceCrossings[dcEdgeFaces[eIdx][1]]

  # minimize the QEF to find the dual vertex
  let bias = qef.massPoint / qef.planes.Float
  var x = qef.minimize(bias)
  if b.sharpFeatures:
    x = pushToPlanes(x, crossings, 2)

  # decide whether to subdivide
  let
    lo = result.center.V3 - v3(result.half, result.half, result.half)
    hi = result.center.V3 + v3(result.half, result.half, result.half)
  let outside =
    x.x < lo.x or x.y < lo.y or x.z < lo.z or
    x.x > hi.x or x.y > hi.y or x.z > hi.z
  var complexFace = false
  for f in 0..5:
    if faceCrossings[f] >= 4:
      # more than one surface sheet crosses this face, the cell must be split
      # to avoid a non-manifold vertex
      complexFace = true
  let relativeError = sqrt(max(qef.errorAt(x), 0)) / (result.half * 2)

  # cells with a face crossed by more than one surface sheet are subdivided
  # even past the resolution level (down to `deepLevel`), otherwise the two
  # sheets would collapse onto one mesh edge pair and pinch the surface
  if level < b.maxLevel and (
      complexFace or
      outside or
      relativeError > b.errorFactor or
      result.half * 2 > b.maxCell):
    result.isLeaf = false
    let sub = span shr 1
    for c in 0..7:
      result.children[c] = b.buildCell(
        li + (c and 1) * sub,
        lj + ((c shr 1) and 1) * sub,
        lk + ((c shr 2) and 1) * sub,
        level + 1)
  else:
    # keep the manifold guarantee: the vertex must lie inside its cell
    let inset = result.half * 1e-4
    result.hasSurface = true
    result.vertex = point3(
      x.x.clamp(lo.x + inset, hi.x - inset),
      x.y.clamp(lo.y + inset, hi.y - inset),
      x.z.clamp(lo.z + inset, hi.z - inset),
    )

proc forceSplit(b: DcBuilder, node: DcNode) =
  ## splits a leaf cell into eight children (used lazily during
  ## polygonization when a leaf has to contribute a vertex it does not have)
  assert node.isLeaf
  assert node.level < b.deepLevel, "cannot split the finest cell"
  let sub = node.span shr 1
  for c in 0..7:
    node.children[c] = b.buildCell(
      node.li + (c and 1) * sub,
      node.lj + ((c shr 1) and 1) * sub,
      node.lk + ((c shr 2) and 1) * sub,
      node.level + 1)
  node.isLeaf = false


proc latticeMin(n: DcNode): array[3, int] =
  ## min corner of the cell in finest lattice units
  [n.li, n.lj, n.lk]


proc leafEdges(node: DcNode): array[12, DcEdge] =
  ## the 12 edges of a leaf cell, in finest lattice units
  const ends: array[12, array[2, int]] = [
    [0, 1], [2, 3], [4, 5], [6, 7],
    [0, 2], [1, 3], [4, 6], [5, 7],
    [0, 4], [1, 5], [2, 6], [3, 7],
  ]
  for eIdx in 0..11:
    var e: DcEdge
    e.axis = eIdx div 4
    e.level = node.level
    let (ca, cb) = (ends[eIdx][0], ends[eIdx][1])
    let
      la = [node.li + (ca and 1) * node.span,
            node.lj + ((ca shr 1) and 1) * node.span,
            node.lk + ((ca shr 2) and 1) * node.span]
      lb = [node.li + (cb and 1) * node.span,
            node.lj + ((cb shr 1) and 1) * node.span,
            node.lk + ((cb shr 2) and 1) * node.span]
    e.i = min(la[0], lb[0])
    e.j = min(la[1], lb[1])
    e.k = min(la[2], lb[2])
    result[eIdx] = e


proc leaves(node: DcNode, op: proc(n: DcNode) {.closure.}) =
  if node.isLeaf:
    op(node)
  else:
    for c in 0..7:
      node.children[c].leaves(op)


proc dcEdgeKey(e: DcEdge): (int, int, int, int, int) =
  (e.axis, e.level, e.i, e.j, e.k)


proc levelSpan(b: DcBuilder, level: int): int =
  ## cell side length at `level`, in finest lattice units
  1 shl (b.deepLevel - level)


proc spanOf(b: DcBuilder, e: DcEdge): int =
  b.levelSpan(e.level)


proc finestStart(b: DcBuilder, e: DcEdge): array[3, int] =
  ## min endpoint of the edge in finest lattice units
  [e.i, e.j, e.k]


proc edgePos(b: DcBuilder, c: array[3, int]): Point3 = point3(
  b.origin.x + c[0].Float * b.cell,
  b.origin.y + c[1].Float * b.cell,
  b.origin.z + c[2].Float * b.cell,
)


proc edgeCrossed(b: DcBuilder, e: DcEdge): bool =
  ## true if the surface crosses this edge (the endpoints change sign)
  let st = b.finestStart(e)
  var c1 = st
  c1[e.axis] += b.spanOf(e)
  b.signAt(st[0], st[1], st[2]) != b.signAt(c1[0], c1[1], c1[2])


proc edgeCrossing(b: DcBuilder, e: DcEdge): (Point3, V3) =
  ## crossing point and outward normal of the surface on this edge
  let st = b.finestStart(e)
  var c1 = st
  c1[e.axis] += b.spanOf(e)
  let
    s0 = addr b.samp(st[0], st[1], st[2])
    s1 = addr b.samp(c1[0], c1[1], c1[2])
    g0 = b.gradientAt(st[0], st[1], st[2])
    g1 = b.gradientAt(c1[0], c1[1], c1[2])
    t = s0.d / (s0.d - s1.d)
    p0 = b.edgePos(st)
    p1 = b.edgePos(c1)
  var n = g0 * (1 - t) + g1 * t
  if n.dot2 < 1e-20:
    n = g0
  result = (p0 + (p1 - p0) * t, n.normalize)


proc halfEdge(b: DcBuilder, axis, level, uh: int, lo: array[3, int],
              mid1, mid2: int): DcEdge =
  ## the half-edge along `axis` at the transverse lattice planes `mid1`/`mid2`,
  ## spanning the `uh`-th half of the cells at `level`;
  ## `lo` is the min corner of the parent cell in finest lattice units
  result.axis = axis
  result.level = level
  let trans = dcTransverse[axis]
  for ax in 0..2:
    let c = if ax == axis: lo[ax] + uh * b.levelSpan(level)
            elif ax == trans[0]: mid1
            else: mid2
    case ax
    of 0: result.i = c
    of 1: result.j = c
    else: result.k = c


# ---------------------------------------------------------------------------
# polygonization
#
# The octree is balanced to the 2:1 condition, and every minimal edge with a
# sign change generates a polygon connecting the vertices of the four cells
# around it ("Dual Contouring of Hermite Data", Ju, Zhou, Hu, 2002). The
# surrounding cells are found by a point-location descent; with the 2:1
# condition their size differs from the edge by at most a factor of two, and
# empty cells are split (they can always provide the cell adjacent to the
# edge, whose corners are the edge endpoints and which therefore changes
# sign). Where a coarse leaf covers two quadrants of an edge, the polygon
# degenerates into one of the transition triangles of the paper.
# ---------------------------------------------------------------------------

proc findLeafAtPosition(b: DcBuilder, li, lj, lk, level: int): DcNode =
  ## the leaf containing the center of the aligned `[li, li + span)` cell
  var node = b.root
  let l = [li, lj, lk]
  let hs = b.levelSpan(level) div 2
  while not node.isLeaf:
    let mid = [node.li + node.span div 2, node.lj + node.span div 2,
               node.lk + node.span div 2]
    var octant = 0
    for ax in 0..2:
      let bit = if l[ax] + hs >= mid[ax]: 1 else: 0
      octant = octant or (bit shl ax)
    node = node.children[octant]
  node

proc balance(b: DcBuilder) =
  ## enforces the 2:1 condition: leaves that touch must differ in size by at
  ## most a factor of two, which bounds the transition cases during
  ## polygonization
  const offsets = block:
    var o: seq[array[3, int]]
    for dx in -1..1:
      for dy in -1..1:
        for dz in -1..1:
          if dx != 0 or dy != 0 or dz != 0:
            o.add [dx, dy, dz]
    o
  while true:
    var toSplit: seq[DcNode] = @[]
    b.root.leaves(proc(n: DcNode) =
      let c0 = [n.li, n.lj, n.lk]
      for off in offsets:
        let c = [c0[0] + n.span div 2 + off[0] * n.span,
                 c0[1] + n.span div 2 + off[1] * n.span,
                 c0[2] + n.span div 2 + off[2] * n.span]
        if c[0] < 0 or c[1] < 0 or c[2] < 0 or
            c[0] >= 1 shl b.deepLevel or c[1] >= 1 shl b.deepLevel or
            c[2] >= 1 shl b.deepLevel:
          continue
        let nb = b.findLeafAtPosition(c[0], c[1], c[2], n.level)
        if nb.span > 2 * n.span and nb.isLeaf:
          var dup = false
          for t in toSplit:
            if t == nb:
              dup = true
          if not dup:
            toSplit.add nb
    )
    if toSplit.len == 0:
      return
    for t in toSplit:
      b.forceSplit(t)


proc polygonizeDC*(sdf: Sdf3, bounds: Bounds3, step: Float,
                   errorFactor = 0.05, sharpFeatures = true): Grid3 {.
    aliases: [toGridDC].} =
  ## translates an SDF into a triangle mesh with Manifold Dual Contouring
  ## on a sparse octree, sampling it with an approximately `step` spacing
  ## inside `bounds`
  ##
  ## The octree adapts to the shape: flat regions are covered by a few large
  ## cells (at most `4 * step` wide), while curved and sharp regions are
  ## refined down to `step`. `errorFactor` controls the curvature-driven
  ## refinement (larger = coarser, 0 disables it), `sharpFeatures` enables
  ## the QEF plane-projection that preserves sharp corners and edges.
  ##
  ## `bounds` should be slightly larger than the shape itself, otherwise the
  ## mesh will have holes at the bounds boundary.

  assert step > 0

  if not bounds.isKnown:
    raise ValueError.newException(
      "cannot polygonize SDF: the provided bounds are empty or infinite; " &
      "provide finite bounds that slightly exceed the shape")

  # the root is a cube slightly exceeding the bounds, so that the surface
  # never touches the root faces and every minimal edge has all four
  # surrounding cells inside the tree
  let margin = step * 2
  var lo = bounds.min.V3 - v3(margin, margin, margin)
  var hi = bounds.max.V3 + v3(margin, margin, margin)
  let size = max(hi.x - lo.x, max(hi.y - lo.y, hi.z - lo.z))
  let boundsCenter = (lo + hi) / 2
  lo = boundsCenter - v3(size, size, size) / 2
  hi = boundsCenter + v3(size, size, size) / 2

  var maxLevel = ceil(log2(size / step)).int.clamp(1, 12)
  let deepLevel = maxLevel + 2
  let cell = size / (1 shl deepLevel).Float

  # The sampling lattice is shifted by a fixed fractional part of the finest
  # cell in each axis. Otherwise a surface plane or point coinciding with
  # lattice planes would produce samples with exactly zero distance and
  # pinch the mesh.
  const frac = [0.31719, 0.68932, 0.45127]

  var b = DcBuilder(
    sdf: sdf,
    origin: point3(
      lo.x + frac[0] * cell,
      lo.y + frac[1] * cell,
      lo.z + frac[2] * cell),
    cell: cell,
    maxLevel: maxLevel,
    gradEps: max(size * 1e-6, 1e-12),
    errorFactor: errorFactor,
    sharpFeatures: sharpFeatures,
    maxCell: step * 4,
    deepLevel: deepLevel,
  )

  b.root = b.buildCell(0, 0, 0, 0)

  b.balance()

  var mesh = Grid3(kind: Triangles)

  proc vertexIndex(node: DcNode): int32 =
    if node.index < 0:
      node.index = mesh.points.len.int32
      mesh.points.add node.vertex
    node.index

  proc collectEdges(): seq[DcEdge] =
    ## all crossed edges of the current surface leaves, deduplicated
    var seen = initHashSet[(int, int, int, int, int)]()
    var res: seq[DcEdge]
    b.root.leaves(proc(n: DcNode) =
      if n.hasSurface:
        for e in n.leafEdges:
          let key = dcEdgeKey(e)
          if key notin seen and b.edgeCrossed(e):
            seen.incl key
            res.add e)
    result = res

  proc resolveSlot(e: DcEdge, t1, t2, s1, s2: int, onSplit: proc(n: DcNode) {.closure.}): DcNode =
    ## the leaf providing the vertex for the slot of edge `e` on the sides
    ## `s1`/`s2` of the transverse axes `t1`/`t2` (each -1 or +1); empty
    ## leaves on the way are split through `onSplit`
    let
      st = b.finestStart(e)
      s = b.spanOf(e)
    var pc = st
    if s1 > 0: pc[t1] += 0 else: pc[t1] -= s
    if s2 > 0: pc[t2] += 0 else: pc[t2] -= s
    var node = b.findLeafAtPosition(pc[0], pc[1], pc[2], e.level)
    let (cp, _) = b.edgeCrossing(e)
    while true:
      if node.isLeaf:
        if node.hasSurface:
          return node
        if node.level == b.deepLevel:
          # a finest empty cell adjacent to the crossing: adopt the crossing
          # point (clamped inside) as its vertex
          let
            lo = point3(node.center.x - node.half, node.center.y - node.half,
                        node.center.z - node.half)
            hi = point3(node.center.x + node.half, node.center.y + node.half,
                        node.center.z + node.half)
          node.vertex = point3(
            cp.x.clamp(lo.x, hi.x), cp.y.clamp(lo.y, hi.y), cp.z.clamp(lo.z, hi.z))
          node.hasSurface = true
          return node
        onSplit(node)
        continue
      # internal: descend into the child under the crossing point, on the
      # slot side of the transverse planes
      let mid = [node.li + node.span div 2, node.lj + node.span div 2,
                 node.lk + node.span div 2]
      var octant = 0
      for ax in 0..2:
        let bit = if ax == e.axis: (if cp.V3[ax] >= mid[ax].Float: 1 else: 0)
          elif ax == t1: (if s1 > 0: 1 else: 0)
          else: (if s2 > 0: 1 else: 0)
        octant = octant or (bit shl ax)
      node = node.children[octant]

  proc emitPolygon(e: DcEdge, slots: array[4, DcNode]) =
    ## the polygon connecting the slot vertices in cyclic order; a coarse leaf
    ## spanning two quadrants of the edge turns it into a transition triangle
    var ids: seq[int32]
    for k in 0..3:
      var dup = false
      for j in 0..<k:
        if slots[j] == slots[k]:
          dup = true
      if not dup:
        ids.add vertexIndex(slots[k])
    if ids.len < 3:
      return
    let (_, n) = b.edgeCrossing(e)
    let alongAxis = [n.x, n.y, n.z][e.axis]
    for k in 1..<(ids.len - 1):
      if alongAxis >= 0:
        mesh.indices.add [ids[0], ids[k], ids[k + 1]]
      else:
        mesh.indices.add [ids[0], ids[k + 1], ids[k]]

  # pass 1: make every crossed edge resolvable. The cells around an edge may
  # be merged into leaves that contain no surface data; such leaves are split
  # here, before any polygon is emitted, so a vertex already participating in
  # a polygon is never invalidated. Splitting can expose new crossed edges
  # (thin surface parts inside the split cells), hence the fixpoint loop.
  while true:
    var mutated = false
    proc splitMutator(node: DcNode) =
      mutated = true
      b.forceSplit(node)

    let edges = collectEdges()
    for e in edges:
      for k in 0..3:
        let
          (t1, t2) = (dcTransverse[e.axis][0], dcTransverse[e.axis][1])
          (s1, s2) = (dcSlotSigns[e.axis][k][0], dcSlotSigns[e.axis][k][1])
        discard resolveSlot(e, t1, t2, s1, s2, splitMutator)
    if not mutated:
      break

  # pass 2: emit the polygons; the tree is final now, so every slot resolves
  # without splitting
  for e in collectEdges():
    var slots: array[4, DcNode]
    for k in 0..3:
      let
        (t1, t2) = (dcTransverse[e.axis][0], dcTransverse[e.axis][1])
        (s1, s2) = (dcSlotSigns[e.axis][k][0], dcSlotSigns[e.axis][k][1])
      slots[k] = resolveSlot(e, t1, t2, s1, s2, proc(n: DcNode) {.closure.} =
        doAssert false, "slot split during polygon emission")
    emitPolygon(e, slots)

  result = mesh


proc polygonizeDC*(sdf: Sdf3, bounds: Bounds3, resolution: int,
                   errorFactor = 0.05, sharpFeatures = true): Grid3 {.
    aliases: [toGridDC].} =
  ## `polygonizeDC` splitting the largest side of `bounds`
  ## into `resolution` steps
  let size = bounds.max.V3 - bounds.min.V3
  let step = max(size.x, max(size.y, size.z)) / resolution.Float
  polygonizeDC(sdf, bounds, step, errorFactor, sharpFeatures)


proc polygonizeDC*(sdf: Sdf3, step: Float,
                   errorFactor = 0.05, sharpFeatures = true): Grid3 {.
    aliases: [toGridDC].} =
  ## `polygonizeDC` using the bounds of the SDF itself
  ## (works only if the SDF has known finite bounds)
  let b = sdf.bounds3
  if not b.isKnown:
    raise ValueError.newException(
      "cannot polygonize SDF: its bounds are unknown (the shape is unbounded, " &
      "or a deformation/repetition operator was used); pass `bounds` explicitly to `polygonizeDC`"
    )
  polygonizeDC(sdf, b, step, errorFactor, sharpFeatures)


proc polygonizeDC*(sdf: Sdf3, resolution: int = 32,
                   errorFactor = 0.05, sharpFeatures = true): Grid3 {.
    aliases: [toGridDC].} =
  ## `polygonizeDC` using the bounds of the SDF itself
  ## (works only if the SDF has known finite bounds)
  let b = sdf.bounds3
  if not b.isKnown:
    raise ValueError.newException(
      "cannot polygonize SDF: its bounds are unknown (the shape is unbounded, " &
      "or a deformation/repetition operator was used); pass `bounds` explicitly to `polygonizeDC`"
    )
  polygonizeDC(sdf, b, resolution, errorFactor, sharpFeatures)
