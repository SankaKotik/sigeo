import std/[math]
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
## - keeps every vertex inside its cell: the minimizer is confined to the cell,
##   and cells where the planes only meet outside of it are subdivided further.
##
## The octree is balanced to the 2:1 condition and every minimal lattice edge
## with a sign change generates a polygon connecting the vertices of the four
## surrounding cells ("Dual Contouring of Hermite Data", Ju, Zhou, Hu,
## SIGGRAPH 2002; "Manifold Dual Contouring", Schaefer, Ju, Warren, TVCG 2007).
##
## A single vertex per cell describes the surface only while the arcs of the
## surface over the cell faces join all the crossings of the cell into one loop
## and at most two crossings lie on every face shared with a neighbor. Cells
## breaking this (two sheets through one cell or face, a corner or an edge of
## the shape touching a cell face) are subdivided past the regular resolution,
## so creases and corners that do not align with the lattice are resolved too.
## The cells of the deepest level cannot be subdivided any more: a cell crossed
## by two separate sheets gets a vertex per sheet there.
##
## Known limitation: features thinner than `step / 8` (thin sheets, needle
## tips, material wedges of shallow concave creases) cannot be resolved by
## sampling; in those places the mesh may contain non-manifold pinch points,
## but it stays closed.


const
  dcExtraLevels = 3
    ## number of levels past the regular resolution that topologically
    ## problematic cells may be subdivided through

  dcMaxDeep = 18
    ## deepest lattice level; lattice coordinates fit `dcCoordBits` bits
    ## with a margin for the points on the far side of the root

  dcCoordBits = 21
    ## bits per coordinate in the lattice point keys

  dcNodeBudget = 4_000_000
    ## the octree stops growing past this many nodes

  dcCellEdges: array[12, array[2, int]] = [
    [0, 1], [2, 3], [4, 5], [6, 7], # along x
    [0, 2], [1, 3], [4, 6], [5, 7], # along y
    [0, 4], [1, 5], [2, 6], [3, 7], # along z
  ]
    ## cell edges, corner c numbered by bits: bit 0 - x, bit 1 - y, bit 2 - z;
    ## the first corner is the one closer to the origin

  dcEdgeFaces: array[12, array[2, int]] = [
    [2, 4], [3, 4], [2, 5], [3, 5], # x edges lie on y and z faces
    [0, 4], [1, 4], [0, 5], [1, 5], # y edges lie on x and z faces
    [0, 2], [1, 2], [0, 3], [1, 3], # z edges lie on x and y faces
  ]
    ## face id = axis * 2 + side (0 = min side, 1 = max side)

  dcTransverse: array[3, array[2, int]] = [
    [1, 2], [2, 0], [0, 1],
  ]
    ## for an edge along axis `a`, the two transverse axes, ordered so that
    ## (axis, first, second) is a right-handed triple

  dcSlotSigns: array[4, array[2, int]] = [
    [+1, +1], [-1, +1], [-1, -1], [+1, -1],
  ]
    ## sides of the four cells around an edge along its two transverse axes
    ## (in the order of `dcTransverse`), counter-clockwise when looked at
    ## against the edge direction

  dcFaceAxes: array[6, array[2, int]] = [
    [1, 2], [1, 2], [0, 2], [0, 2], [0, 1], [0, 1],
  ]
    ## the two axes a face lies in, indexed by face id

  dcNeighborOffsets: array[26, array[3, int]] = block:
    var o: array[26, array[3, int]]
    var i = 0
    for dx in -1..1:
      for dy in -1..1:
        for dz in -1..1:
          if dx != 0 or dy != 0 or dz != 0:
            o[i] = [dx, dy, dz]
            inc i
    o


type
  DcMap[T] = object
    ## open-addressing hash map with int64 keys, linear probing
    keys: seq[int64]
      ## -1 marks an empty slot
    vals: seq[T]
    mask: int
    count: int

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

  DcNode = object
    ci, cj, ck: int32
      ## min corner as a cell index at `level`
    level: int8
    isLeaf: bool
    children: array[8, int32]
    hasVertex: bool
      ## true for leaves carrying a dual vertex
    twoSheets: bool
      ## true for leaves carrying two vertices, one per surface sheet;
      ## their extra data is kept in `DcBuilder.sheets`
    d: array[8, Float]
      ## signed distances at the corners
    vertex: Point3
      ## dual vertex (leaves with `hasVertex`)
    index: int32
      ## index in the output mesh points, -1 until emitted

  DcSheets = object
    ## the second vertex of a leaf with `twoSheets`
    vertex: Point3
    index: int32
      ## index in the output mesh points, -1 until emitted
    edgeSheet: int16
      ## sheet of the surface crossing each cell edge: bit `e` is set when
      ## the crossing on the edge `e` belongs to the second sheet

  DcBuilder = object
    sdf: Sdf3
    origin: Point3
      ## lattice point (0, 0, 0)
    unit: Float
      ## spacing of the finest lattice
    maxLevel: int
      ## regular resolution level, its cells are `step` wide
    deep: int
      ## deepest level of the tree, `maxLevel + dcExtraLevels`
    gradEps: Float
      ## step for numeric gradient estimation
    errorFactor: Float
    sharpFeatures: bool
    maxCell: Float
      ## surface cells coarser than this are subdivided further
    samples: DcMap[Float]
      ## lattice points -> signed distances
    crossings: DcMap[(V3, V3)]
      ## crossed lattice edges -> (point on the surface, outward normal)
    sheets: DcMap[DcSheets]
      ## node -> its second vertex, for leaves with `twoSheets`
    nodes: seq[DcNode]
      ## octree nodes, the root is 0
    nodeMap: DcMap[int32]
      ## (level, cell) -> node
    queue: seq[int32]
      ## leaves waiting to be checked for balancing


# ---------------------------------------------------------------------------
# hash map
# ---------------------------------------------------------------------------


proc initDcMap[T](m: var DcMap[T], capacity: int) =
  var n = 16
  while n < capacity * 2:
    n = n shl 1
  m.keys = newSeq[int64](n)
  for i in 0..<n:
    m.keys[i] = -1
  m.vals = newSeq[T](n)
  m.mask = n - 1
  m.count = 0


proc dcHash(key: int64): int {.inline.} =
  var h = key.uint64
  h = (h xor (h shr 30)) * 0xbf58476d1ce4e5b9'u64
  h = (h xor (h shr 27)) * 0x94d049bb133111eb'u64
  h = h xor (h shr 31)
  (h and 0x7fff_ffff_ffff_ffff'u64).int


proc slot[T](m: var DcMap[T], key: int64): int {.inline.} =
  ## slot holding `key`, or the empty slot it belongs to
  var i = dcHash(key) and m.mask
  while m.keys[i] != -1 and m.keys[i] != key:
    i = (i + 1) and m.mask
  i


proc get[T](m: var DcMap[T], key: int64): int {.inline.} =
  ## slot holding `key`, -1 if missing
  let i = m.slot(key)
  if m.keys[i] == key: i else: -1


proc grow[T](m: var DcMap[T]) =
  var n: DcMap[T]
  n.initDcMap(m.keys.len)
  for i in 0..<m.keys.len:
    if m.keys[i] != -1:
      let j = n.slot(m.keys[i])
      n.keys[j] = m.keys[i]
      n.vals[j] = m.vals[i]
      inc n.count
  m = n


proc put[T](m: var DcMap[T], key: int64, val: T): int =
  ## stores `val` under `key` (replacing an old value), returns the slot
  if (m.count + 1) * 2 > m.keys.len:
    m.grow
  let i = m.slot(key)
  if m.keys[i] == -1:
    m.keys[i] = key
    inc m.count
  m.vals[i] = val
  i


proc sampleKey(li, lj, lk: int): int64 {.inline.} =
  li.int64 or (lj.int64 shl dcCoordBits) or
    (lk.int64 shl (2 * dcCoordBits))


proc nodeKey(level: int; ci, cj, ck: int32): int64 {.inline.} =
  level.int64 or (ci.int64 shl 5) or (cj.int64 shl (5 + dcMaxDeep)) or
    (ck.int64 shl (5 + 2 * dcMaxDeep))


proc edgeKey(axis, level, ei, ej, ek: int): int64 {.inline.} =
  axis.int64 or (level.int64 shl 2) or (ei.int64 shl 7) or
    (ej.int64 shl (7 + dcMaxDeep)) or
    (ek.int64 shl (7 + 2 * dcMaxDeep))


# ---------------------------------------------------------------------------
# sampling: signed distances and gradients on the dyadic lattice, all cached
# ---------------------------------------------------------------------------


proc latticePos(b: var DcBuilder, li, lj, lk: int): Point3 {.inline.} =
  point3(
    b.origin.x + li.Float * b.unit,
    b.origin.y + lj.Float * b.unit,
    b.origin.z + lk.Float * b.unit,
  )


proc distAt(b: var DcBuilder, li, lj, lk: int): Float =
  ## signed distance at a lattice point, computed on the first request
  let key = sampleKey(li, lj, lk)
  let i = b.samples.get(key)
  if i >= 0:
    return b.samples.vals[i]
  let d = b.sdf.dist(b.latticePos(li, lj, lk))
  discard b.samples.put(key, d)
  d


proc knownDist(b: var DcBuilder, li, lj, lk: int): Float =
  ## signed distance at the lattice point if it was sampled, NaN otherwise
  ## (points outside of the root are never sampled)
  let lim = 1 shl b.deep
  if li < 0 or lj < 0 or lk < 0 or li > lim or lj > lim or lk > lim:
    return Float(NaN)
  let i = b.samples.get(sampleKey(li, lj, lk))
  if i >= 0: b.samples.vals[i] else: Float(NaN)


proc fieldGradient(b: var DcBuilder, p: Point3): V3 =
  ## normalized SDF gradient at `p`, estimated with central differences
  let e = b.gradEps
  var g = v3(
    (b.sdf.dist(point3(p.x + e, p.y, p.z)) - b.sdf.dist(point3(p.x - e, p.y, p.z))) / (2 * e),
    (b.sdf.dist(point3(p.x, p.y + e, p.z)) - b.sdf.dist(point3(p.x, p.y - e, p.z))) / (2 * e),
    (b.sdf.dist(point3(p.x, p.y, p.z + e)) - b.sdf.dist(point3(p.x, p.y, p.z - e))) / (2 * e),
  )
  if g.dot2 < 1e-20:
    g = v3(1, 0, 0)  # degenerate field, any direction works as a fallback
  else:
    g = g.normalize
  g


proc stepToSurface(b: var DcBuilder, q, n: V3; d: Float): V3 =
  ## one Newton step of `q` onto the surface along the field (`n` is the field
  ## gradient at `q`, `d` the distance); a step landing on the other side
  ## (the field is steeper than a distance) is halved
  result = q - n * d
  if b.sdf.dist(result.Point3) * d < 0:
    result = (q + result) / 2


proc crossingData(b: var DcBuilder, axis, level, ei, ej, ek: int;
                  pa, pb: Point3; da, db: Float): (V3, V3) =
  ## Hermite data for the lattice edge with the min endpoint `ei, ej, ek`:
  ## a point of the surface crossed by the edge and the outward normal there,
  ## cached per edge.
  ##
  ## The crossing is first interpolated from the endpoint distances and then
  ## bisected along the edge: the distances describe the nearest surface, which
  ## next to a crease can be the other face, so the interpolation alone can be
  ## off by a large part of the edge. The normal is taken from the field on the
  ## outside of the crossing, where the nearest surface is the one being crossed.
  let key = edgeKey(axis, level, ei, ej, ek)
  let i = b.crossings.get(key)
  if i >= 0:
    return b.crossings.vals[i]

  let
    t0 = da / (da - db)
    p0 = pa + (pb - pa) * t0
    d0 = b.sdf.dist(p0)
  # bracket of the crossing along the edge, `tOut` on the outside
  var
    tIn = (if da > 0: 1.0 else: 0.0)
    tOut = 1.0 - tIn
  if d0 < 0:
    tIn = t0
  else:
    tOut = t0
  for it in 0..<4:
    let tm = (tIn + tOut) / 2
    if b.sdf.dist(pa + (pb - pa) * tm) < 0:
      tIn = tm
    else:
      tOut = tm
  var q = pa + (pb - pa) * tOut
  let n = b.fieldGradient(q)
  result = (b.stepToSurface(q.V3, n, b.sdf.dist(q)), n)
  discard b.crossings.put(key, result)


# ---------------------------------------------------------------------------
# QEF: accumulation, minimization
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


proc minimize(q: DcQef, bias: V3): V3 =
  ## QEF minimizer, damped towards `bias` (the mass point) along the
  ## rank-deficient directions of the constraint matrix: solves the regularized
  ## system `(A + λ I) (x - bias) = b - A bias` with a Cholesky factorization
  if q.planes == 0:
    return bias
  var rhs: array[3, Float]
  for i in 0..2:
    rhs[i] = q.atb[i] - (q.ata[i][0] * bias.x + q.ata[i][1] * bias.y +
      q.ata[i][2] * bias.z)
  let lam = 1e-4 * max(q.ata[0][0], max(q.ata[1][1], q.ata[2][2]))
  let
    a00 = q.ata[0][0] + lam
    a11 = q.ata[1][1] + lam
    a22 = q.ata[2][2] + lam
  let
    l00 = sqrt(a00)
    l10 = q.ata[0][1] / l00
    l11 = sqrt(a11 - l10 * l10)
    l20 = q.ata[0][2] / l00
    l21 = (q.ata[1][2] - l20 * l10) / l11
    l22 = sqrt(a22 - l20 * l20 - l21 * l21)
  let
    y0 = rhs[0] / l00
    y1 = (rhs[1] - l10 * y0) / l11
    y2 = (rhs[2] - l20 * y0 - l21 * y1) / l22
  let
    z2 = y2 / l22
    z1 = (y1 - l21 * z2) / l11
    z0 = (y0 - l10 * z1 - l20 * z2) / l00
  bias + v3(z0, z1, z2)


proc pushToPlanes(x: V3, crossings: openArray[(V3, V3)], iterations: int): V3 =
  ## iteratively projects the minimizer onto the constraint planes;
  ## sharpens corners and edges that the plain QEF smoothing rounds off
  result = x
  for it in 0..<iterations:
    for (p, n) in crossings:
      result += n * (n.dot(p) - n.dot(result))


proc confine(qef: DcQef, m: V3; bounds: V3): V3 =
  ## pulls the minimizer `m` of the QEF into the box `-bounds .. bounds` with
  ## projected gradient steps (the largest eigenvalue of the matrix is at most
  ## the number of planes, so the step cannot overshoot)
  result = vclamp(m, -bounds, bounds)
  for it in 0..<8:
    var g: V3
    for i in 0..2:
      g[i] = qef.ata[i][0] * result.x + qef.ata[i][1] * result.y +
        qef.ata[i][2] * result.z - qef.atb[i]
    result = vclamp(result - g * (1 / qef.planes.Float), -bounds, bounds)


proc snapToSurface(b: var DcBuilder; x, center, bounds: V3): V3 =
  ## moves the cell-relative point `x` onto the surface with one Newton step
  ## along the field. The tangent planes of a curved surface do not share a
  ## point, so the QEF minimizer sits slightly off the surface (outside convex
  ## parts, inside concave ones); at sharp features it lies on it already.
  let w = (center + x).Point3
  let r = b.stepToSurface(w.V3, b.fieldGradient(w), b.sdf.dist(w)) - center
  vclamp(r, -bounds, bounds)


proc fitVertex(b: var DcBuilder; crossings: openArray[(V3, V3)];
               center, bounds: V3): V3 =
  ## the dual vertex (cell-relative) of a single sheet described by
  ## `crossings`: the QEF minimizer confined to the cell and put on the surface
  var qef = DcQef()
  for (p, n) in crossings:
    qef.addPlane(n, p)
  var m = qef.minimize(qef.massPoint / qef.planes.Float)
  if b.sharpFeatures:
    m = pushToPlanes(m, crossings, 2)
  b.snapToSurface(confine(qef, m, bounds), center, bounds)


# ---------------------------------------------------------------------------
# sheets: the surface inside a cell may consist of several separate sheets
# ---------------------------------------------------------------------------


proc sheetCost(a, b: (V3, V3); size: Float): Float =
  ## dissimilarity of two crossings: the distance of each crossing point from
  ## the tangent plane of the other plus the angle between their normals
  let
    (pa, na) = a
    (pb, nb) = b
  na.dot(pb - pa).abs + nb.dot(pa - pb).abs + (1 - na.dot(nb)) * size


proc clusterCrossings(crossings: openArray[(V3, V3)]; edgeOf: openArray[int];
                      size: Float): array[12, int8] =
  ## groups the crossings of a cell into sheets: crossings joined by an arc of
  ## the surface over a cell face belong to the same sheet, so two crossings
  ## on a face are joined, and four (two sheets through one face) are joined
  ## in pairs picked by the similarity of their tangent planes.
  ## Returns the sheet id of each crossing, numbered from 0.
  let n = min(crossings.len, 12)
  var parent: array[12, int8]
  for k in 0..<n:
    parent[k] = k.int8

  proc find(k: int): int8 =
    result = k.int8
    while parent[result] != result:
      result = parent[result]
    var c = k.int8
    while parent[c] != c:
      let next = parent[c]
      parent[c] = result
      c = next

  for f in 0..5:
    var c: array[12, int8]
    var m = 0
    for k in 0..<n:
      if f == dcEdgeFaces[edgeOf[k]][0] or f == dcEdgeFaces[edgeOf[k]][1]:
        c[m] = k.int8
        inc m
    while m >= 2:
      var
        best = Float(Inf)
        bi = 1
        bj = 0
      for i in 1..<m:
        for j in 0..<i:
          let cost = sheetCost(crossings[c[i]], crossings[c[j]], size)
          if cost < best:
            best = cost
            bi = i
            bj = j
      parent[find(c[bi])] = find(c[bj])
      c[bi] = c[m - 1]
      if bj == m - 1:
        bj = bi
      c[bj] = c[m - 2]
      dec m, 2

  var count = 0
  for k in 0..<n:
    var id = -1
    for j in 0..<k:
      if find(j) == find(k):
        id = result[j]
        break
    if id < 0:
      id = count
      inc count
    result[k] = id.int8


proc sheetCrossings(crossings: openArray[(V3, V3)]; sheets: openArray[int8];
                    id: int8): tuple[data: array[12, (V3, V3)], n: int] =
  ## the crossings belonging to the sheet `id`
  for k in 0..<min(crossings.len, 12):
    if sheets[k] == id:
      result.data[result.n] = crossings[k]
      inc result.n


# ---------------------------------------------------------------------------
# octree construction
# ---------------------------------------------------------------------------


proc addNode(b: var DcBuilder, node: DcNode): int32 =
  result = b.nodes.len.int32
  b.nodes.add node
  discard b.nodeMap.put(nodeKey(node.level.int, node.ci, node.cj, node.ck), result)


proc splitNode(b: var DcBuilder, idx: int32)
  ## forward declaration: `build` splits through it


proc build(b: var DcBuilder, level, ci, cj, ck: int;
           d: array[8, Float]): int32 =
  ## builds the octree node for the cell with the min corner index `ci, cj, ck`
  ## at `level`, `d` are the signed distances at its corners
  let
    shift = b.deep - level
    span = 1 shl shift
    size = span.Float * b.unit
  var node = DcNode(
    ci: ci.int32, cj: cj.int32, ck: ck.int32,
    level: level.int8, isLeaf: true, index: -1, d: d,
  )
  let full = b.nodes.len > dcNodeBudget  # the tree is at its size limit
  var extra = DcSheets()  # data of the second vertex, for two-sheet cells

  var inside = 0
  for c in 0..7:
    if d[c] < 0:
      inside = inside or (1 shl c)

  var split = false

  if inside == 0 or inside == 255:
    # No corner changes sign. The surface can still pass through the cell, but
    # a distance field is 1-Lipschitz: no point of the cell is closer to it
    # than to the nearest corner, and the nearest corner is at most half the
    # cell diagonal away. Cells whose closest corner is farther than that are
    # proven empty. Fields deformed faster than a distance (a twist) are
    # scaled by the rate observed on the cell edges.
    var
      minAbs = Float(Inf)
      lipschitz = 1.0
    for c in 0..7:
      minAbs = min(minAbs, abs(d[c]))
    for e in 0..11:
      lipschitz = max(lipschitz,
        abs(d[dcCellEdges[e][0]] - d[dcCellEdges[e][1]]) / size)
    split = not full and level < b.maxLevel and
      minAbs <= size * 0.8660254037844386 * lipschitz
  else:
    let
      li = ci shl shift
      lj = cj shl shift
      lk = ck shl shift
      corner = b.latticePos(li, lj, lk)
      far = b.latticePos(li + span, lj + span, lk + span)
      # the middle of the cell: the finest lattice has no point there
      center = point3(
        (corner.x + far.x) / 2, (corner.y + far.y) / 2, (corner.z + far.z) / 2)
    template cornerLattice(c: int): array[3, int] = [
      li + (c and 1) * span,
      lj + ((c shr 1) and 1) * span,
      lk + ((c shr 2) and 1) * span,
    ]

    if size > b.maxCell * (1 + 1e-9):
      # too coarse for a leaf regardless of the surface inside
      split = true
    else:
      # collect Hermite data: crossings on the cell edges
      var crossings: array[12, (V3, V3)]  # (position, normal), cell-relative
      var edgeOf: array[12, int]  # the cell edge of each crossing
      var nCross = 0
      var faceCross: array[6, int]
      var qef = DcQef()
      for e in 0..11:
        let
          ca = dcCellEdges[e][0]
          cb = dcCellEdges[e][1]
        if ((inside shr ca) and 1) == ((inside shr cb) and 1):
          continue
        let
          la = cornerLattice(ca)
          lb = cornerLattice(cb)
          pa = b.latticePos(la[0], la[1], la[2])
          pb = b.latticePos(lb[0], lb[1], lb[2])
          (surfacePoint, n) = b.crossingData(
            e div 4, level, la[0], la[1], la[2], pa, pb, d[ca], d[cb])
        let pos = surfacePoint - center.V3
        crossings[nCross] = (pos, n)
        edgeOf[nCross] = e
        inc nCross
        qef.addPlane(n, pos)
        inc faceCross[dcEdgeFaces[e][0]]
        inc faceCross[dcEdgeFaces[e][1]]

      # A cell described by a single vertex needs the arcs of the surface over
      # its faces to join all the crossings into one loop: two separate sheets
      # or a fold touching the cell in disjoint arcs do not fit a single vertex.
      let sheets = clusterCrossings(
        crossings.toOpenArray(0, nCross - 1),
        edgeOf.toOpenArray(0, nCross - 1), size)
      var nSheets = 0
      for k in 0..<nCross:
        nSheets = max(nSheets, sheets[k].int + 1)

      var m = qef.minimize(qef.massPoint / qef.planes.Float)
      if b.sharpFeatures:
        m = pushToPlanes(m, crossings.toOpenArray(0, nCross - 1), 2)

      let
        half = size / 2
        bounds = v3(half, half, half)
        x = confine(qef, m, bounds)
      let relativeError = sqrt(max(qef.errorAt(x), 0)) / size
      # Confining the minimizer to the cell raised the error a lot: the
      # constraint planes meet outside of the cell (the unconstrained minimizer
      # is pulled to the cell boundary along rank-deficient directions, where
      # the constraints leave a whole plane or line of minimizers), the surface
      # has more than one sheet here or folds next to the cell. On a curved
      # sheet the planes do not meet either, but confining the minimizer
      # changes little there.
      let misfit = sqrt(max(qef.errorAt(x) - qef.errorAt(m), 0)) / size > 0.1

      # cells with a topologically problematic surface keep subdividing past
      # the regular resolution; curvature and size criteria stop there
      split = nSheets > 1 or misfit or
        (level < b.maxLevel and b.errorFactor > 0 and
          relativeError > b.errorFactor)
      for f in 0..5:
        if faceCross[f] >= 4:
          # more than one sheet crosses this face: the polygons around its
          # crossings would stack up on the edge between the two cells
          split = true
      if level >= b.deep or full:
        split = false
      if not split:
        node.hasVertex = true
        if nSheets == 2 and level >= b.deep:
          # the deepest cells cannot be split any more: the two sheets
          # get a vertex each
          node.twoSheets = true
          extra.index = -1
          for s in 0..1:
            let (data, n) = sheetCrossings(
              crossings.toOpenArray(0, nCross - 1), sheets, s.int8)
            let v = b.fitVertex(data.toOpenArray(0, n - 1), center.V3, bounds)
            let w = center + v
            if s == 0:
              node.vertex = w
            else:
              extra.vertex = w
          for k in 0..<nCross:
            if sheets[k] == 1:
              extra.edgeSheet = extra.edgeSheet or (1 shl edgeOf[k]).int16

        else:
          let w = center + b.snapToSurface(x, center.V3, bounds)
          node.vertex = w

  result = b.addNode(node)
  if node.twoSheets:
    discard b.sheets.put(result.int64, extra)
  if split:
    b.splitNode(result)


proc splitNode(b: var DcBuilder, idx: int32) =
  ## splits the leaf `idx` into eight children, each built with the regular
  ## criteria (so the children may split further); the corner values of the
  ## children come from the 3x3x3 lattice of the cell
  let n = b.nodes[idx]
  let
    shift = b.deep - n.level.int
    hs = (1 shl shift) div 2
    li = n.ci.int shl shift
    lj = n.cj.int shl shift
    lk = n.ck.int shl shift
  b.nodes[idx].isLeaf = false
  b.nodes[idx].hasVertex = false
  b.nodes[idx].twoSheets = false
  for o in 0..7:
    var dc: array[8, Float]
    for c in 0..7:
      # corner `c` of child `o` is the lattice point `(o + c) / 2` of the cell:
      # a corner of the cell when the bits coincide, a new sample otherwise
      let
        ga = (o and 1) + (c and 1)
        gb = ((o shr 1) and 1) + ((c shr 1) and 1)
        gc = ((o shr 2) and 1) + ((c shr 2) and 1)
      if (ga and 1) == 0 and (gb and 1) == 0 and (gc and 1) == 0:
        dc[c] = n.d[(o and 1) or (((o shr 1) and 1) shl 1) or
          (((o shr 2) and 1) shl 2)]
      else:
        dc[c] = b.distAt(li + ga * hs, lj + gb * hs, lk + gc * hs)
    b.nodes[idx].children[o] = b.build(
      n.level.int + 1,
      n.ci.int * 2 + (o and 1),
      n.cj.int * 2 + ((o shr 1) and 1),
      n.ck.int * 2 + ((o shr 2) and 1),
      dc,
    )


# ---------------------------------------------------------------------------
# octree refinement
#
# After the top-down construction the leaves are checked from a work queue,
# and every split feeds the new leaves (and the leaf neighbors of the split
# cell) back into the queue, so the rules below hold for the final tree:
#
# - 2:1 balance: leaves that touch differ in size by at most a factor of two,
#   so the cells around a minimal lattice edge have the size of the edge or
#   twice that;
# - a leaf whose edge hides a sign change at the next finer level (both ends
#   outside, the midpoint inside) is split, otherwise the finer neighbors
#   would generate extra polygons for an edge that looks uncrossed here;
# - a leaf without a vertex is split when finer lattice edges on its boundary
#   change sign, as it has to provide a vertex for the polygons around them;
# - a leaf sharing a face with a finer leaf that has more than two crossings
#   on the shared part of the face is split, otherwise its single vertex
#   would connect two sheets passing through that face.
# ---------------------------------------------------------------------------


proc signChanged(a, b: Float): bool {.inline.} =
  not a.isNaN and not b.isNaN and (a < 0) != (b < 0)


proc leafCovering(b: var DcBuilder, level, ci, cj, ck: int): int32 =
  ## the leaf containing the cell `ci, cj, ck` of `level`; -1 when the region
  ## is subdivided finer than `level`
  var
    l = level
    x = ci
    y = cj
    z = ck
  while true:
    let i = b.nodeMap.get(nodeKey(l, x.int32, y.int32, z.int32))
    if i >= 0:
      let idx = b.nodeMap.vals[i]
      return (if b.nodes[idx].isLeaf: idx else: -1)
    if l == 0:
      return -1
    dec l
    x = x shr 1
    y = y shr 1
    z = z shr 1


proc pushLeaves(b: var DcBuilder, idx: int32) =
  let n = b.nodes[idx]
  if n.isLeaf:
    b.queue.add idx
  else:
    for o in 0..7:
      b.pushLeaves(n.children[o])


proc splitAndNotify(b: var DcBuilder, idx: int32) =
  ## splits the leaf `idx`, queues its leaf descendants for checking and
  ## re-queues the leaves next to it (their boundary got finer samples)
  let lvl = b.nodes[idx].level.int
  b.splitNode(idx)
  b.pushLeaves(idx)
  let n = b.nodes[idx]
  for off in dcNeighborOffsets:
    let
      x = n.ci.int + off[0]
      y = n.cj.int + off[1]
      z = n.ck.int + off[2]
    if x < 0 or y < 0 or z < 0 or
        x >= (1 shl lvl) or y >= (1 shl lvl) or z >= (1 shl lvl):
      continue
    let m = b.leafCovering(lvl, x, y, z)
    if m >= 0 and b.nodes[m].level.int == lvl:
      b.queue.add m


proc forceSplitTo(b: var DcBuilder, idx: int32, targetLevel: int) =
  ## splits the leaf `idx` and whichever of its leaf descendants stay coarser
  ## than `targetLevel`
  if not b.nodes[idx].isLeaf or b.nodes[idx].level.int >= targetLevel:
    return
  if b.nodes.len > dcNodeBudget:
    return
  b.splitAndNotify(idx)
  for o in 0..7:
    b.forceSplitTo(b.nodes[idx].children[o], targetLevel)


proc assignFallbackVertex(b: var DcBuilder, idx: int32) =
  ## a leaf that cannot be split any more but has to provide a vertex:
  ## the point of the cell closest to the surface
  let n = b.nodes[idx]
  var best = 0
  for c in 1..7:
    if abs(n.d[c]) < abs(n.d[best]):
      best = c
  let
    shift = b.deep - n.level.int
    span = 1 shl shift
    li = (n.ci.int shl shift) + (best and 1) * span
    lj = (n.cj.int shl shift) + ((best shr 1) and 1) * span
    lk = (n.ck.int shl shift) + ((best shr 2) and 1) * span
    p = b.latticePos(li, lj, lk)
    q = b.stepToSurface(p.V3, b.fieldGradient(p), n.d[best])
  let
    lo = b.latticePos(n.ci.int shl shift, n.cj.int shl shift, n.ck.int shl shift)
    hi = b.latticePos(n.ci.int shl shift + span, n.cj.int shl shift + span,
      n.ck.int shl shift + span)
  b.nodes[idx].vertex = point3(
    q.x.clamp(min(lo.x, hi.x), max(lo.x, hi.x)),
    q.y.clamp(min(lo.y, hi.y), max(lo.y, hi.y)),
    q.z.clamp(min(lo.z, hi.z), max(lo.z, hi.z)),
  )
  b.nodes[idx].hasVertex = true


proc finerFaceIsComplex(b: var DcBuilder; n: DcNode; axis, side: int): bool =
  ## true when a finer leaf adjacent to the face `axis * 2 + side` of the leaf
  ## `n` has more than two crossings on the shared part of the face: two
  ## sheets pass through it, which the single vertex of `n` would pinch together
  let
    lvl = n.level.int
    c = [n.ci.int, n.cj.int, n.ck.int]
    across = 2 * (c[axis] + (if side == 1: 1 else: -1)) + (if side == 1: 0 else: 1)
    face = axis * 2 + 1 - side  # the same face seen from the other side
  for u in 0..1:
    for v in 0..1:
      var q = [2 * c[0], 2 * c[1], 2 * c[2]]
      q[axis] = across
      q[dcFaceAxes[face][0]] += u
      q[dcFaceAxes[face][1]] += v
      let m = b.leafCovering(lvl + 1, q[0], q[1], q[2])
      if m < 0:
        continue
      let mn = b.nodes[m]
      var count = 0
      for e in 0..11:
        if (face == dcEdgeFaces[e][0] or face == dcEdgeFaces[e][1]) and
            (mn.d[dcCellEdges[e][0]] < 0) != (mn.d[dcCellEdges[e][1]] < 0):
          inc count
      if count > 2:
        return true
  false


proc checkLeaf(b: var DcBuilder, idx: int32) =
  ## restores the balancing and consistency rules around the leaf `idx`
  if not b.nodes[idx].isLeaf:
    return  # split while it was waiting in the queue
  let n = b.nodes[idx]
  let
    lvl = n.level.int
    shift = b.deep - lvl
    span = 1 shl shift
    li = n.ci.int shl shift
    lj = n.cj.int shl shift
    lk = n.ck.int shl shift

  var split = false

  # 2:1 balance: the neighbors may be at most one level coarser
  for off in dcNeighborOffsets:
    let
      x = n.ci.int + off[0]
      y = n.cj.int + off[1]
      z = n.ck.int + off[2]
    if x < 0 or y < 0 or z < 0 or
        x >= (1 shl lvl) or y >= (1 shl lvl) or z >= (1 shl lvl):
      continue
    let m = b.leafCovering(lvl, x, y, z)
    if m >= 0 and b.nodes[m].level.int < lvl - 1:
      b.forceSplitTo(m, lvl - 1)
    elif m < 0 and off[0] * off[1] == 0 and off[1] * off[2] == 0 and
        off[0] * off[2] == 0:
      # the neighbor across the face is subdivided: the crossings its leaves
      # see on the shared face must fit the single vertex of this leaf
      let axis = (if off[0] != 0: 0 elif off[1] != 0: 1 else: 2)
      if b.finerFaceIsComplex(n, axis, (if off[axis] > 0: 1 else: 0)):
        split = true

  for e in 0..11:
    let
      ca = dcCellEdges[e][0]
      cb = dcCellEdges[e][1]
    let mid = b.knownDist(
      li + ((ca and 1) + (cb and 1)) * span div 2,
      lj + (((ca shr 1) and 1) + ((cb shr 1) and 1)) * span div 2,
      lk + (((ca shr 2) and 1) + ((cb shr 2) and 1)) * span div 2,
    )
    if mid.isNaN:
      continue
    if n.hasVertex:
      # the edge is uncrossed here but crossed at the finer level
      split = split or (
        (mid < 0) != (n.d[ca] < 0) and (mid < 0) != (n.d[cb] < 0) and
        (n.d[ca] < 0) == (n.d[cb] < 0))
    else:
      # a finer crossed edge on the boundary needs a vertex from this leaf
      split = split or signChanged(mid, n.d[ca]) or signChanged(mid, n.d[cb])

  if not split and not n.hasVertex:
    # finer edges inside the faces: between the face center and the edge midpoints
    let base = [li, lj, lk]
    for f in 0..5:
      var c = [li + span div 2, lj + span div 2, lk + span div 2]
      c[f div 2] = (if (f and 1) == 0: base[f div 2] else: base[f div 2] + span)
      let cd = b.knownDist(c[0], c[1], c[2])
      if cd.isNaN:
        continue
      for t in dcFaceAxes[f]:
        for s in [-1, 1]:
          var m = c
          m[t] += s * span div 2
          if signChanged(cd, b.knownDist(m[0], m[1], m[2])):
            split = true

  if not split:
    return
  if lvl < b.deep and b.nodes.len <= dcNodeBudget:
    b.splitAndNotify(idx)
  elif not b.nodes[idx].hasVertex:
    b.assignFallbackVertex(idx)


proc refine(b: var DcBuilder) =
  ## balances the octree and enforces the consistency rules
  b.queue = newSeqOfCap[int32](b.nodes.len + 16)
  for i in countdown(b.nodes.len - 1, 0):
    if b.nodes[i].isLeaf:
      b.queue.add i.int32
  while b.queue.len > 0:
    b.checkLeaf(b.queue.pop())


# ---------------------------------------------------------------------------
# polygonization
#
# Every crossed minimal edge of a surface leaf (an edge that no finer leaf
# touches) generates one polygon connecting the vertices of the four leaves
# around it, in cyclic order. Where a leaf covers two quadrants of the edge,
# the polygon degenerates into one of the transition triangles of the paper.
# ---------------------------------------------------------------------------


proc meshIndex(b: var DcBuilder, mesh: var Grid3; leaf, sheet: int32): int32 =
  ## index of the vertex of the leaf `leaf` in `mesh`, adding the point on
  ## the first use; `sheet` selects the second vertex of a two-sheet leaf
  var index: int32
  var point: Point3
  if sheet == 0:
    index = b.nodes[leaf].index
    point = b.nodes[leaf].vertex
  else:
    let i = b.sheets.get(leaf.int64)
    index = b.sheets.vals[i].index
    point = b.sheets.vals[i].vertex
  if index < 0:
    index = mesh.points.len.int32
    mesh.points.add point
    if sheet == 0:
      b.nodes[leaf].index = index
    else:
      b.sheets.vals[b.sheets.get(leaf.int64)].index = index
  index


proc emitPolygon(b: var DcBuilder, mesh: var Grid3;
                 slots, sheets: array[4, int32]; forward: bool;
                 outN: V3) =
  var ids: array[4, int32]
  var count = 0
  for q in 0..3:
    var dup = false
    for r in 0..<count:
      if slots[r] == slots[q] and sheets[r] == sheets[q]:
        dup = true
    if dup:
      continue
    ids[count] = b.meshIndex(mesh, slots[q], sheets[q])
    inc count
  if count < 3:
    return
  # the winding above is the ideal one, but distorted dual vertices can still
  # fold a triangle back on itself: check every triangle against the outward
  # surface normal of the edge and swap its winding when it faces inward.
  # swapping indices keeps the polygon watertight.
  for k in 1..<(count - 1):
    var i1 = ids[k]
    var i2 = ids[k + 1]
    if not forward:
      swap(i1, i2)
    if outN.dot2 > 0:
      let
        a = mesh.points[ids[0]].V3
        p = mesh.points[i1].V3
        c = mesh.points[i2].V3
      if (p - a).cross(c - a).dot(outN) < 0:
        swap(i1, i2)
    mesh.indices.add [ids[0], i1, i2]


proc setupBuilder(b: var DcBuilder, sdf: Sdf3, bounds: Bounds3, step: Float;
                   errorFactor: Float, sharpFeatures: bool) =
  ## prepares the builder for `sdf` inside `bounds` and builds the octree
  assert step > 0

  if not bounds.isKnown:
    raise ValueError.newException(
      "cannot polygonize SDF: the provided bounds are empty or infinite; " &
      "provide finite bounds that slightly exceed the shape")

  # The root is a cube of side `2^maxLevel * step` (so the regular cells are
  # exactly `step` wide) centered on the bounds: it always exceeds the bounds
  # by at least `2 * step`, so the surface never touches the root faces and
  # every minimal edge has all four surrounding cells inside the tree.
  let margin = step * 2
  let
    lo = bounds.min.V3 - v3(margin, margin, margin)
    hi = bounds.max.V3 + v3(margin, margin, margin)
  let size = max(hi.x - lo.x, max(hi.y - lo.y, hi.z - lo.z))
  let boundsCenter = (lo + hi) / 2
  let maxLevel = ceil(log2(size / step)).int.clamp(1, dcMaxDeep - dcExtraLevels)
  let
    rootSide = step * (1 shl maxLevel).Float
    deep = maxLevel + dcExtraLevels

  # The sampling lattice is shifted by a fixed fractional part of the step in
  # each axis. Otherwise a surface plane or point coinciding with lattice
  # planes would produce samples with exactly zero distance and pinch the mesh.
  const frac = [0.31719, 0.68932, 0.45127]
  let cubeMin = boundsCenter - v3(rootSide / 2, rootSide / 2, rootSide / 2)

  # gradient step for central differences: well below the resolution and the
  # size of the scene, but far above the rounding error of the coordinates
  let coords = max(abs(lo.x), max(abs(lo.y), abs(lo.z)))
  let gradEps = max(min(size * 1e-6, step * 1e-3), max(coords * 1e-10, 1e-12))

  b = DcBuilder(
    sdf: sdf,
    origin: point3(
      cubeMin.x + frac[0] * step,
      cubeMin.y + frac[1] * step,
      cubeMin.z + frac[2] * step),
    unit: rootSide / (1 shl deep).Float,
    maxLevel: maxLevel,
    deep: deep,
    gradEps: gradEps,
    errorFactor: errorFactor,
    sharpFeatures: sharpFeatures,
    maxCell: step * 4,
  )
  b.samples.initDcMap(4096)
  b.nodeMap.initDcMap(4096)
  b.crossings.initDcMap(4096)
  b.sheets.initDcMap(64)

  var d: array[8, Float]
  let rootSpan = 1 shl deep
  for c in 0..7:
    d[c] = b.distAt(
      (c and 1) * rootSpan, ((c shr 1) and 1) * rootSpan, ((c shr 2) and 1) * rootSpan)
  discard b.build(0, 0, 0, 0, d)
  b.refine()


proc sheetOf(b: var DcBuilder, leaf: int32; axis: int;
              edge: array[3, int]): int32 =
  ## the sheet of the surface crossing the lattice edge with the min endpoint
  ## `edge` on the boundary of the leaf `leaf` (0 for single-vertex leaves)
  if not b.nodes[leaf].twoSheets:
    return 0
  let n = b.nodes[leaf]
  let
    shift = b.deep - n.level.int
    span = 1 shl shift
    li = n.ci.int shl shift
    lj = n.cj.int shl shift
    lk = n.ck.int shl shift
  result = 0
  for e in 0..11:
    if (e shr 2) != axis:
      continue
    let a = dcCellEdges[e][0]
    if li + (a and 1) * span == edge[0] and
        lj + ((a shr 1) and 1) * span == edge[1] and
        lk + ((a shr 2) and 1) * span == edge[2]:
      let i = b.sheets.get(leaf.int64)
      return ((b.sheets.vals[i].edgeSheet shr e) and 1).int32


proc emitMesh(b: var DcBuilder): Grid3 =
  ## triangulates the polygons of the final octree
  result = Grid3(kind: Triangles)
  var seen: DcMap[int32]
  seen.initDcMap(1024)

  for idx in 0 ..< b.nodes.len:
    let n = b.nodes[idx]
    if not (n.isLeaf and n.hasVertex):
      continue
    let
      lvl = n.level.int
      shift = b.deep - lvl
      span = 1 shl shift
      li = n.ci.int shl shift
      lj = n.cj.int shl shift
      lk = n.ck.int shl shift
    for e in 0..11:
      let
        ca = dcCellEdges[e][0]
        cb = dcCellEdges[e][1]
      if (n.d[ca] < 0) == (n.d[cb] < 0):
        continue
      let axis = e shr 2
      var edge = [
        li + (ca and 1) * span,
        lj + ((ca shr 1) and 1) * span,
        lk + ((ca shr 2) and 1) * span,
      ]
      if seen.get(edgeKey(axis, lvl, edge[0], edge[1], edge[2])) >= 0:
        continue
      discard seen.put(edgeKey(axis, lvl, edge[0], edge[1], edge[2]), 0)

      # the four cells around the edge, counter-clockwise around its axis
      var
        slots: array[4, int32]
        sheets: array[4, int32]
        minimal = true
      var cell = edge
      for t in 0..2:
        cell[t] = cell[t] shr shift
      for q in 0..3:
        var c = cell
        c[dcTransverse[axis][0]] += (if dcSlotSigns[q][0] > 0: 0 else: -1)
        c[dcTransverse[axis][1]] += (if dcSlotSigns[q][1] > 0: 0 else: -1)
        let m = b.leafCovering(lvl, c[0], c[1], c[2])
        if m < 0:
          minimal = false  # a finer leaf touches the edge: its sub-edges are processed instead
          break
        slots[q] = m
        sheets[q] = b.sheetOf(m, axis, edge)
      if not minimal:
        continue
      # the outward surface normal cached at this crossing orients the triangles
      let ci = b.crossings.get(edgeKey(axis, lvl, edge[0], edge[1], edge[2]))
      let outN = if ci >= 0: b.crossings.vals[ci][1] else: v3(0, 0, 0)
      # the outside lies towards the second endpoint: the polygon normal
      # follows the positive edge axis
      b.emitPolygon(result, slots, sheets, n.d[cb] > n.d[ca], outN)


proc polygonizeDC*(sdf: Sdf3, bounds: Bounds3, step: Float,
                   errorFactor = 0.05, sharpFeatures = true): Grid3 {.
    aliases: [toGridDC].} =
  ## translates an SDF into a triangle mesh with Manifold Dual Contouring
  ## on a sparse octree, sampling it with a `step` spacing inside `bounds`
  ##
  ## The octree adapts to the shape: flat regions are covered by a few large
  ## cells (at most `4 * step` wide), while curved and sharp regions are
  ## refined down to `step`. `errorFactor` controls the curvature-driven
  ## refinement (larger = coarser, 0 disables it), `sharpFeatures` enables
  ## the QEF plane-projection that preserves sharp corners and edges.
  ##
  ## `bounds` should be slightly larger than the shape itself, otherwise the
  ## mesh will have holes at the bounds boundary.
  ##
  ## The mesh is closed and manifold, except for the features thinner than
  ## `step / 8` that the sampling cannot resolve (see the module doc).

  var b: DcBuilder
  b.setupBuilder(sdf, bounds, step, errorFactor, sharpFeatures)
  b.emitMesh()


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
