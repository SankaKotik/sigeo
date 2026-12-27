import std/[math, hashes, sets, algorithm, tables, sequtils, bitops]
import ../macros/[genAliases]
import ../core/[vectors, points, bounds2, bounds3]
import ./[common, ast]


## Mathematical optimizer of SDF functions.
##
## An SDF is a syntax tree of operators applied to primitives (`SdfAst`). `optimize` simplifies
## the tree and compiles it into a single distance function again:
##
## - boolean algebra: nested unions, intersections and subtractions become flat,
##   `union(a, a)` is `a`, `union(a, subtract(a, b))` is `a`, `intersection(a, union(a, b))`
##   is `a`, `xor(a, a)` and `subtract(a, a)` are empty shapes;
## - operators that change nothing are removed: translation by zero, scaling by one, rotation
##   by zero angle, rounding by zero, elongation by zero, two mirrors across the same plane;
##   mirrors across different planes are merged into one node;
## - smooth operations with a non-positive transition size become plain ones;
## - `opXor` evaluates each of its operands twice, the compiled function does once;
## - sines and cosines of rotations and the inverse placement of `opTransform`
##   are computed once instead of on every call;
## - a primitive that is an operand of an operator is called directly, without the closure
##   of the operator in between;
## - in unions and subtractions a shape is not evaluated when the point is too far from its
##   bounds to affect the result, and many shapes are grouped into a hierarchy of bounding boxes;
##   a shape is tested only when skipping it saves more than the test costs
##   (two spheres are faster to evaluate than to test, a hundred of them are not).
##
## The result only differs from the original function by rounding errors of the bounds checks.
## Shapes whose function can return less than the distance to their own bounds
## (`lowerBound`, like `sdEllipsoid`) are never skipped, so the result stays correct for them too.
##
## ```nim
## let shape = sdSphere(p3(0, 0, 0), 1).opUnion(sdBox(p3(1.5, 0, 0), v3(1, 0.5, 0.5)))
## let mesh = shape.optimized.polygonize(step = 0.05)
## ```


type
  SdfOptOptions* = object
    prune*: bool = true
      ## do not evaluate shapes of unions and subtractions that are too far from the point
      ## to affect the result

  SdfOptInfo* = object
    ## what `optimize` did
    sourceNodes*, nodes*: int
      ## number of different nodes in the tree before and after the simplification
    sharedNodes*: int
      ## nodes that are used in several places of the tree
    prunableNodes*: int
      ## shapes that are not evaluated when they are too far from the point
    clusters*: int
      ## bounding box hierarchies built for unions and subtractions

  BoxTest = object
    ## relation of a point to a bounding box
    outside*: bool
      ## the point is strictly outside of the box
    d2*: Float
      ## squared distance to the box, 0 for a point inside it

  DistFn[P] = proc(p: P): Float {.closure.}
    ## compiled node: the distance at the point. Inside the tree `P` is the vector type;
    ## the root of the tree is compiled for the point type, so it becomes the `dist` of the shape


#region helpers


template vec[P](p: P): auto =
  ## the point as a vector (a vector is its own "point")
  when P is GVec2 or P is GVec3: p
  else: p.toVec

template point[P](p: P): auto =
  ## the vector as a point
  when P is GVec2 or P is GVec3: p.toPoint
  else: p

template larger(a, b: Float): Float =
  ## the bigger of the two (`max` of the standard library also handles NaN and is slower);
  ## the arguments are evaluated more than once, so they must be plain variables
  (if a >= b: a else: b)

template smaller(a, b: Float): Float =
  ## the smaller of the two, with the same restrictions as `larger`
  (if a <= b: a else: b)

proc boxTest[V](p, bmin, bmax: V): BoxTest {.inline.} =
  let
    ex = larger(bmin.x - p.x, p.x - bmax.x)
    ey = larger(bmin.y - p.y, p.y - bmax.y)
  when V is GVec3:
    let ez = larger(bmin.z - p.z, p.z - bmax.z)
    result.outside = ex > 0 or ey > 0 or ez > 0
    if result.outside:
      let
        cx = larger(ex, 0)
        cy = larger(ey, 0)
        cz = larger(ez, 0)
      result.d2 = cx*cx + cy*cy + cz*cz
  else:
    result.outside = ex > 0 or ey > 0
    if result.outside:
      let
        cx = larger(ex, 0)
        cy = larger(ey, 0)
      result.d2 = cx*cx + cy*cy

proc maskedAbs[V](v: V, axes: set[SdfAxis]): V =
  result = v
  if axX in axes: result.x = result.x.abs
  if axY in axes: result.y = result.y.abs
  when V is GVec3:
    if axZ in axes: result.z = result.z.abs

proc tiled[V](p, spacing: V): V =
  when V is GVec2: v2(tile(p.x, spacing.x), tile(p.y, spacing.y))
  else: v3(tile(p.x, spacing.x), tile(p.y, spacing.y), tile(p.z, spacing.z))

proc tiledLimited[V](p, spacing, limit: V): V =
  when V is GVec2:
    v2(tileLimited(p.x, spacing.x, limit.x), tileLimited(p.y, spacing.y, limit.y))
  else:
    v3(
      tileLimited(p.x, spacing.x, limit.x),
      tileLimited(p.y, spacing.y, limit.y),
      tileLimited(p.z, spacing.z, limit.z),
    )

proc isZero[V](v: V): bool =
  result = v.x == 0 and v.y == 0
  when V is GVec3: result = result and v.z == 0

proc component[V](v: V, axis: SdfAxis): Float =
  case axis
  of axX: v.x
  of axY: v.y
  of axZ:
    when V is GVec3: v.z
    else: 0

const
  leafCost* = 3
    ## rough cost of one evaluation of a primitive, in ticks of about 2.5 ns
    ## (a sphere takes 1.5, a polygon can take twenty times more)
  nodeCost* = 2
    ## rough cost of one evaluation of an operator: a call of its closure and its arithmetic
  testCost* = 4
    ## rough cost of one test of a point against the bounds of a shape

proc evalCost[V, S](n: SdfAst[V, S], visited: var HashSet[SdfAst[V, S]]): int =
  ## rough cost of one evaluation of the node
  if n == nil or n in visited: return 0
  visited.incl n
  result = nodeCost
  case n.kind
  of saLeaf:
    result = leafCost
  of saExtrusion, saRevolution:
    var visited2 = initHashSet[SdfAst2]()
    result += n.shape2.evalCost(visited2)
  else:
    n.withOperands: result += kid.evalCost(visited)

proc evalCost[V, S](n: SdfAst[V, S]): int =
  var visited = initHashSet[SdfAst[V, S]]()
  n.evalCost(visited)

proc pruningPays(costs: seq[int]): bool =
  ## whether skipping the shapes saves more than the tests of their bounds cost: a point
  ## enters about `log2(n) + 2` groups of the hierarchy (one test each) and about two of
  ## the shapes are evaluated, each of the others is skipped about half of the time.
  ## Two cheap spheres are faster to evaluate than to test, a hundred of them are not
  let
    n = costs.len
    total = costs.sum
  if n == 0: return false
  if n == 1: return total > testCost
  if n == 2: return min(costs[0], costs[1]) > 2 * testCost
  (total - 2 * total div n) > (fastLog2(n.uint32).int + 2) * testCost

proc sameBounds[V, S](n, kid: SdfAst[V, S]): bool =
  ## whether the bounds of `kid` are the bounds of `n`: the bounds of an intersection lie
  ## inside the bounds of each of its shapes, so this means that the other shapes of
  ## an intersection do not make it smaller than `kid`
  result = kid.bounded and
    kid.bmin.x >= n.bmin.x and kid.bmax.x <= n.bmax.x and
    kid.bmin.y >= n.bmin.y and kid.bmax.y <= n.bmax.y
  when V is GVec3:
    result = result and kid.bmin.z >= n.bmin.z and kid.bmax.z <= n.bmax.z

#endregion


#region simplifying the tree


type
  Normalizer[V, S] = ref object of RootObj
    ## simplifies a syntax tree
    cache: Table[SdfAst[V, S], SdfAst[V, S]]
      ## simplified node for every already processed input node
    pool: Table[Hash, seq[SdfAst[V, S]]]
      ## nodes known to be different, grouped by structural hash
    inner: ref RootObj
      ## `Normalizer[V2, Sdf2]` for the 2D shapes of extrusions and revolutions
      ## (a generic type cannot refer to its own other instantiation directly)


proc emptyAst[V, S](kind: static SdfAstKind): SdfAst[V, S] =
  ## a new node of the given kind with no operands
  SdfAst[V, S](kind: kind)

proc copyAst[V, S](n: SdfAst[V, S]): SdfAst[V, S] =
  ## a new node with the same operator, parameters and bounds, but old operands
  ## (they are to be replaced with simplified ones)
  result = SdfAst[V, S]()
  result[] = n[]
  result.a = nil
  result.b = nil
  result.children.setLen(0)
  result.prunable = false

proc copyBounds[V, S](n: var SdfAst[V, S], source: SdfAst[V, S]) =
  n.bounded = source.bounded
  n.bmin = source.bmin
  n.bmax = source.bmax


proc intern[V, S](nm: Normalizer[V, S], n: SdfAst[V, S]): SdfAst[V, S] =
  ## returns the node equal to `n` that is already used in the tree, or `n` if there is none;
  ## so equal subtrees become one shared subtree
  let h = n.hashAst
  for m in nm.pool.getOrDefault(h):
    if m.sameAst(n): return m
  nm.pool.mgetOrPut(h, @[]).add n
  n


proc norm[V, S](nm: Normalizer[V, S], n: SdfAst[V, S]): SdfAst[V, S]
  ## forward declaration


proc simplify[V, S](nm: Normalizer[V, S], n: SdfAst[V, S]): SdfAst[V, S] =
  ## the node with simplified operands; may return an operand (or a new node of another kind)
  ## if the operator changes nothing
  case n.kind

  of saLeaf:
    result = n

  of saUnion:
    # union(union(a, b), c) is union(a, b, c); union(a, a) is a
    var kids: seq[SdfAst[V, S]]
    var seen = initHashSet[SdfAst[V, S]]()
    for c in n.operands:
      let cn = nm.norm(c)
      if cn.kind == saUnion:
        for cc in cn.children:
          if cc notin seen:
            seen.incl cc
            kids.add cc
      elif cn notin seen:
        seen.incl cn
        kids.add cn

    # union(a, subtract(a, b)) is a
    result = n.copyAst
    result.children = kids.filterIt(not (it.kind == saSubtraction and it.a in seen))
    if result.children.len == 1: result = result.children[0]

  of saIntersection:
    # intersection(intersection(a, b), c) is intersection(a, b, c); intersection(a, a) is a
    var kids: seq[SdfAst[V, S]]
    var seen = initHashSet[SdfAst[V, S]]()
    for c in n.operands:
      let cn = nm.norm(c)
      if cn.kind == saIntersection:
        for cc in cn.children:
          if cc notin seen:
            seen.incl cc
            kids.add cc
      elif cn notin seen:
        seen.incl cn
        kids.add cn

    # intersection(a, union(a, b)) is a
    result = n.copyAst
    result.children = kids.filterIt(not (it.kind == saUnion and it.children.anyIt(it in seen)))
    if result.children.len == 1: result = result.children[0]

  of saSubtraction:
    # subtract(subtract(x, a), b) is subtract(x, a, b)
    var base = nm.norm(n.a)
    var subs: seq[SdfAst[V, S]]
    var seen = initHashSet[SdfAst[V, S]]()
    if base.kind == saSubtraction:
      for c in base.children:
        if c notin seen:
          seen.incl c
          subs.add c
      base = base.a
    for c in n.children:
      let cn = nm.norm(c)
      if cn notin seen:
        seen.incl cn
        subs.add cn

    if subs.len == 0:
      result = base
    elif subs.len == 1 and subs[0] == base:
      # a shape without itself is empty, the function is the absolute value
      result = emptyAst[V, S](saOnion)
      result.a = base
      result.k = 0
      result.copyBounds(n)
    else:
      result = n.copyAst
      result.a = base
      result.children = subs

  of saXor:
    let
      a = nm.norm(n.a)
      b = nm.norm(n.b)
    if a == b:
      # a shape xor itself is empty, the function is the absolute value
      result = emptyAst[V, S](saOnion)
      result.a = a
      result.k = 0
      result.copyBounds(n)
    else:
      result = n.copyAst
      result.a = a
      result.b = b

  of saSym:
    # mirrors across the same plane cancel each other, different ones merge into one node
    var a = nm.norm(n.a)
    var axes = n.axes
    if a.kind == saSym:
      axes = (axes - a.axes) + (a.axes - axes)
      a = a.a
    if axes == {}:
      result = a
    else:
      result = n.copyAst
      result.a = a
      result.axes = axes

  of saTranslate:
    result = nm.norm(n.a)
    if not n.offset.isZero:
      let a = result
      result = n.copyAst
      result.a = a

  of saScale:
    result = nm.norm(n.a)
    if n.factor != 1:
      let a = result
      result = n.copyAst
      result.a = a

  of saRotate:
    result = nm.norm(n.a)
    if n.angle != 0:
      let a = result
      result = n.copyAst
      result.a = a

  of saRound, saElongate:
    let a = nm.norm(n.a)
    if (n.kind == saRound and n.k == 0) or (n.kind == saElongate and n.halfSize.isZero):
      result = a
    else:
      result = n.copyAst
      result.a = a

  of saSmoothUnion, saSmoothSubtraction, saSmoothIntersection:
    let
      a = nm.norm(n.a)
      b = nm.norm(n.b)
    if n.k <= 0:
      # there is no smooth transition, and `smoothMin` is not defined for such `k`
      var plain = case n.kind
        of saSmoothUnion: emptyAst[V, S](saUnion)
        of saSmoothSubtraction: emptyAst[V, S](saSubtraction)
        else: emptyAst[V, S](saIntersection)
      plain.a = a
      plain.b = b
      plain.children = if plain.kind == saSubtraction: @[b] else: @[]
      plain.copyBounds(n)
      result = nm.simplify(plain)
    else:
      result = n.copyAst
      result.a = a
      result.b = b

  of saExtrusion, saRevolution:
    if nm.inner == nil: nm.inner = Normalizer[V2, Sdf2]()
    result = n.copyAst
    result.shape2 = Normalizer[V2, Sdf2](nm.inner).norm(n.shape2)

  else:
    result = n.copyAst
    result.a = nm.norm(n.a)
    if n.b != nil: result.b = nm.norm(n.b)


proc norm[V, S](nm: Normalizer[V, S], n: SdfAst[V, S]): SdfAst[V, S] =
  ## simplified node with shared (interned) subtrees
  if n == nil: return nil
  if nm.cache.hasKey(n): return nm.cache[n]
  result = nm.intern(nm.simplify(n))
  nm.cache[n] = result


#endregion


#region analysis of the simplified tree


proc markPrunable[V, S](n: SdfAst[V, S]) =
  ## sets `prunable`: whether the function is never less than the distance to its bounds,
  ## so the shape can be skipped where it is too far to affect a union or a subtraction.
  ## An intersection can be skipped only if one of its operands can be skipped and has
  ## the same bounds (like a shape cut by a plane: the plane does not make the shape smaller
  ## than its bounding box), because the bigger of the values wins outside of these bounds.
  ## A negative rounding turns the function into a lower bound of the distance,
  ## like the primitives with `lowerBound` set
  n.prunable = n.bounded and (
    case n.kind
    of saLeaf: not n.sdf.lowerBound
    of saUnion: n.children.allIt(it.prunable)
    of saSubtraction: n.a.prunable
    of saIntersection, saSmoothIntersection: n.operands.anyIt(it.prunable and n.sameBounds(it))
    of saXor, saSmoothUnion: n.a.prunable and n.b.prunable
    of saSmoothSubtraction: n.a.prunable
    of saScale: n.factor > 0 and n.a.prunable
    of saExtrusion, saRevolution: n.shape2.prunable
    of saRound: n.k >= 0 and n.a.prunable
    of saRepetition, saTwist, saBend, saDisplace: false
    else: n.a.prunable)


proc markPrunable[V, S](n: SdfAst[V, S], visited: var HashSet[SdfAst[V, S]]) =
  if n == nil or n in visited: return
  visited.incl n
  case n.kind
  of saExtrusion, saRevolution:
    var visited2 = initHashSet[SdfAst2]()
    n.shape2.markPrunable(visited2)
  else:
    n.withOperands: kid.markPrunable(visited)
  n.markPrunable


proc countPrunable[V, S](n: SdfAst[V, S], visited: var HashSet[SdfAst[V, S]]): int =
  if n == nil or n in visited: return 0
  visited.incl n
  result = (if n.prunable: 1 else: 0)
  case n.kind
  of saExtrusion, saRevolution:
    var visited2 = initHashSet[SdfAst2]()
    result += n.shape2.countPrunable(visited2)
  else:
    n.withOperands: result += kid.countPrunable(visited)


proc countUses[V, S](
  n: SdfAst[V, S], visited: var HashSet[SdfAst[V, S]], uses: var CountTable[SdfAst[V, S]],
) =
  ## counts the references to every node of the tree (the 2D shapes of extrusions and
  ## revolutions are separate trees, their nodes are not counted)
  if n == nil or n in visited: return
  visited.incl n
  case n.kind
  of saExtrusion, saRevolution, saLeaf:
    discard
  else:
    n.withOperands:
      uses.inc(kid)
      kid.countUses(visited, uses)


#endregion


#region compiling the tree


type
  ClusterNode[V, S] = object
    ## one shape that can be skipped in a union or a subtraction, or a pair of smaller groups
    bmin*, bmax*: V
      ## bounding box of the shape or the group
    left*, right*: int32
      ## the groups, -1 for a single shape
    axis*: SdfAxis
    split*: Float
      ## the groups are separated along `axis` at `split`: the centers of the shapes
      ## of the left group lie before it, of the right group after it
    fn*: DistFn[V]
      ## the shape, when `left < 0` and the shape is not a primitive; otherwise nil,
      ## and a primitive is called through `sdf` directly
    sdf*: S

  Cluster[V, S] = object
    ## bounding box hierarchy of the shapes that `optimize` may skip in a union or a subtraction
    nodes*: seq[ClusterNode[V, S]]

  Operand[V, S] = object
    ## an operand of a node: its compiled function, or the primitive itself
    ## (a primitive is called directly, without one more closure call)
    fn*: DistFn[V]
    leaf*: S

  Compiler[V, S] = ref object of RootObj
    ## compiles a simplified syntax tree into distance functions
    options: SdfOptOptions
    fns: Table[SdfAst[V, S], DistFn[V]]
      ## compiled function of every node that is not a primitive
    inner: ref RootObj
      ## `Compiler[V2, Sdf2]` for the 2D shapes of extrusions and revolutions
      ## (a generic type cannot refer to its own other instantiation directly)
    clusters: int


proc compile[Pt, V, S](c: Compiler[V, S], n: SdfAst[V, S]): DistFn[Pt]
  ## forward declaration


proc operand[V, S](c: Compiler[V, S], n: SdfAst[V, S]): Operand[V, S] =
  if n.kind == saLeaf: Operand[V, S](leaf: n.sdf)
  else:
    Operand[V, S](fn: compile[V, V, S](c, n))

template value[V, S](o: Operand[V, S], q: V): Float =
  (if o.fn != nil: o.fn(q) else: o.leaf.dist(q.toPoint))


proc buildCluster[V, S](
  c: Compiler[V, S], nodes: seq[SdfAst[V, S]], tree: var seq[ClusterNode[V, S]],
): int32 =
  ## appends the group of `nodes` to `tree` and returns its index: the shapes are split
  ## into two groups of equal size along the axis in which their centers are spread most,
  ## and the same is done for each group
  result = tree.len.int32
  tree.add ClusterNode[V, S](bmin: nodes[0].bmin, bmax: nodes[0].bmax, left: -1, right: -1)
  if nodes.len == 1:
    let n = nodes[0]
    if n.kind == saLeaf: tree[result].sdf = n.sdf
    else: tree[result].fn = compile[V, V, S](c, n)
    return

  var centroids = newSeq[V](nodes.len)
  for i, n in nodes:
    tree[result].bmin = vmin(tree[result].bmin, n.bmin)
    tree[result].bmax = vmax(tree[result].bmax, n.bmax)
    centroids[i] = (n.bmin + n.bmax) * 0.5

  var
    axis = axX
    spread = Float(-1)
  for a in SdfAxis:
    var
      hi = -Float(Inf)
      lo = Float(Inf)
    for cen in centroids:
      hi = max(hi, cen.component(a))
      lo = min(lo, cen.component(a))
    if hi - lo > spread:
      spread = hi - lo
      axis = a

  var order = toSeq(0..<nodes.len)
  order.sort(proc(i, j: int): int = cmp(centroids[i].component(axis), centroids[j].component(axis)))
  var left = newSeq[SdfAst[V, S]](order.len div 2)
  var right = newSeq[SdfAst[V, S]](order.len - left.len)
  for k, i in order:
    if k < left.len: left[k] = nodes[i]
    else: right[k - left.len] = nodes[i]
  tree[result].left = c.buildCluster(left, tree)
  tree[result].right = c.buildCluster(right, tree)
  tree[result].axis = axis
  tree[result].split = (centroids[order[left.len - 1]].component(axis) +
    centroids[order[left.len]].component(axis)) * 0.5

proc clusterOf[V, S](c: Compiler[V, S], nodes: seq[SdfAst[V, S]]): Cluster[V, S] =
  ## bounding box hierarchy of the shapes that can be skipped; empty if there are none
  if nodes.len == 0: return
  discard c.buildCluster(nodes, result.nodes)
  inc c.clusters

proc clusterMin[V, S](cl: ptr Cluster[V, S], p: V, horizon: Float): Float {.inline.} =
  ## the minimum of the distances to the shapes of the hierarchy, or any bigger value
  ## if the minimum is not less than `horizon`. The groups are visited starting from the
  ## one the point belongs to by the split, and every group is tested against its bounds
  ## once, so the groups that are further than the minimum found so far are never entered
  var
    m = horizon
    # the median split makes the hierarchy at most 64 levels deep for any real number of shapes
    stack {.noInit.}: array[64, int32]
    top = -1
  template visit(i: int32) =
    ## the shape, or the group: its nearer side is taken off the stack first
    let node = addr cl[].nodes[i]
    if node.left < 0:
      let d = (if node.fn != nil: node.fn(p) else: node.sdf.dist(p.toPoint))
      m = smaller(m, d)
    elif p.component(node.axis) < node.split:
      inc top; stack[top] = node.right
      inc top; stack[top] = node.left
    else:
      inc top; stack[top] = node.left
      inc top; stack[top] = node.right
  # the root is a whole union, there is nothing to test it against
  visit(0)
  while top >= 0:
    let i = stack[top]
    dec top
    let t = p.boxTest(cl[].nodes[i].bmin, cl[].nodes[i].bmax)
    if t.outside and t.d2 >= m*m: continue
    visit(i)
  m

proc compile[Pt, V, S](c: Compiler[V, S], n: SdfAst[V, S]): DistFn[Pt] =
  ## the function of the node; `Pt` is `V` for the nodes inside the tree and the point type
  ## for the root of the tree (so the root becomes the `dist` of the shape without a wrapper)
  when Pt is V:
    if c.fns.hasKey(n): return c.fns[n]

  var f: DistFn[Pt]

  case n.kind

  of saLeaf:
    let s = n.sdf
    f = proc(p: Pt): Float = s.dist(p.point)

  of saTranslate:
    let
      a = c.operand(n.a)
      offset = n.offset
    f = proc(p: Pt): Float = a.value(p.vec - offset)

  of saRotate:
    # the sine and cosine are computed once, not on every call
    let a = c.operand(n.a)
    when V is GVec2:
      let
        center = n.center
        ca = cos(-n.angle)
        sn = sin(-n.angle)
      f = proc(p: Pt): Float =
        let v = p.vec - center
        a.value(center + (v*ca + v2(-v.y, v.x)*sn))
    else:
      let
        center = n.center
        axis = n.axis
        ca = cos(-n.angle)
        sn = sin(-n.angle)
      f = proc(p: Pt): Float =
        let v = p.vec - center
        a.value(center + (v*ca + cross(v, axis)*sn + axis*dot(v, axis)*(1 - ca)))

  of saScale:
    let
      a = c.operand(n.a)
      factor = n.factor
    f = proc(p: Pt): Float = a.value(p.vec / factor) * factor

  of saTransform:
    when V is GVec3:
      # the inverse placement is computed once, not on every call
      let
        a = c.operand(n.a)
        inv = n.cs.inverse
      f = proc(p: Pt): Float = a.value(p.vec.Point3.transformBy(inv).V3)
    else:
      doAssert false

  of saSym:
    let
      a = c.operand(n.a)
      axes = n.axes
    f = proc(p: Pt): Float = a.value(p.vec.maskedAbs(axes))

  of saElongate:
    let
      a = c.operand(n.a)
      h = n.halfSize
    f = proc(p: Pt): Float =
      let v = p.vec
      a.value(v - vclamp(v, -h, h))

  of saElongateExact:
    when V is GVec3:
      let
        a = c.operand(n.a)
        h = n.halfSize
      f = proc(p: Pt): Float =
        let q = vabs(p.vec) - h
        a.value(vmax(q, Float(0))) + min(max(q.x, max(q.y, q.z)), 0)
    else:
      doAssert false

  of saRepetition:
    let
      a = c.operand(n.a)
      spacing = n.spacing
    f = proc(p: Pt): Float = a.value(p.vec.tiled(spacing))

  of saLimitedRepetition:
    let
      a = c.operand(n.a)
      spacing = n.spacing
      limit = n.limit
    f = proc(p: Pt): Float = a.value(p.vec.tiledLimited(spacing, limit))

  of saTwist:
    when V is GVec3:
      let
        a = c.operand(n.a)
        k = n.k
      f = proc(p: Pt): Float =
        let
          v = p.vec
          cs = (k*v.y).cos
          sn = (k*v.y).sin
        a.value(v3(cs*v.x + sn*v.z, v.y, -sn*v.x + cs*v.z))
    else:
      doAssert false

  of saBend:
    when V is GVec3:
      let
        a = c.operand(n.a)
        k = n.k
      f = proc(p: Pt): Float =
        let
          v = p.vec
          cs = (k*v.x).cos
          sn = (k*v.x).sin
        a.value(v3(cs*v.x + sn*v.y, -sn*v.x + cs*v.y, v.z))
    else:
      doAssert false

  of saExtrusion:
    when V is GVec3:
      if c.inner == nil: c.inner = Compiler[V2, Sdf2](options: c.options)
      let
        a = Compiler[V2, Sdf2](c.inner).operand(n.shape2)
        h = n.amount
      f = proc(p: Pt): Float =
        let
          v = p.vec
          d = a.value(v2(v.x, v.y))
          w = v2(d, v.z.abs - h)
        min(max(w.x, w.y), 0) + vmax(w, 0).length
    else:
      doAssert false

  of saRevolution:
    when V is GVec3:
      if c.inner == nil: c.inner = Compiler[V2, Sdf2](options: c.options)
      let
        a = Compiler[V2, Sdf2](c.inner).operand(n.shape2)
        o = n.amount
      f = proc(p: Pt): Float =
        let v = p.vec
        a.value(v2(v2(v.x, v.z).length - o, v.y))
    else:
      doAssert false

  of saRound:
    let
      a = c.operand(n.a)
      r = n.k
    f = proc(p: Pt): Float = a.value(p.vec) - r

  of saOnion:
    let
      a = c.operand(n.a)
      t = n.k
    f = proc(p: Pt): Float = a.value(p.vec).abs - t

  of saUnion, saSubtraction:
    # the shapes that cannot be skipped are always evaluated; the others form a hierarchy
    # of bounding boxes, where a shape is not evaluated if the point is too far from it
    # to change the minimum. Unions and subtractions of two shapes, the most common ones,
    # get a function without the hierarchy
    var
      always: seq[Operand[V, S]]
      skippable: seq[SdfAst[V, S]]
    let subtracting = n.kind == saSubtraction
    let base = (if subtracting: c.operand(n.a) else: Operand[V, S]())
    let kids = (if subtracting: n.children else: n.operands)
    var costs: seq[int]
    for kid in kids:
      if c.options.prune and kid.prunable:
        skippable.add kid
        costs.add kid.evalCost
      else:
        always.add c.operand(kid)
    if not pruningPays(costs):
      # testing the bounds of these shapes costs more than evaluating them
      for kid in skippable: always.add c.operand(kid)
      skippable.setLen(0)

    if skippable.len == 1:
      # one shape that can be skipped: a single test of its bounds
      let
        skip = c.operand(skippable[0])
        (smin, smax) = (skippable[0].bmin, skippable[0].bmax)
      if subtracting:
        f = proc(p: Pt): Float =
          let v = p.vec
          var m = base.value(v)
          for g in always: m = max(m, -g.value(v))
          # the removed shape matters only where it is not further than the base
          let t = v.boxTest(smin, smax)
          if not (t.outside and t.d2 >= m*m): m = max(m, -skip.value(v))
          m
      else:
        f = proc(p: Pt): Float =
          let v = p.vec
          var m = Float(Inf)
          for g in always: m = min(m, g.value(v))
          let t = v.boxTest(smin, smax)
          if not (t.outside and t.d2 >= m*m): m = min(m, skip.value(v))
          m

    elif not subtracting and skippable.len == 2 and always.len == 0:
      let
        x = c.operand(skippable[0])
        y = c.operand(skippable[1])
        (xmin, xmax) = (skippable[0].bmin, skippable[0].bmax)
        (ymin, ymax) = (skippable[1].bmin, skippable[1].bmax)
      f = proc(p: Pt): Float =
        let v = p.vec
        let
          tx = v.boxTest(xmin, xmax)
          ty = v.boxTest(ymin, ymax)
        # the nearer shape goes first: its distance is the bar for the other one
        if ty.outside and (not tx.outside or tx.d2 <= ty.d2):
          let dx = x.value(v)
          if ty.d2 >= dx*dx: return dx
          min(dx, y.value(v))
        else:
          let dy = y.value(v)
          if tx.outside and tx.d2 >= dy*dy: return dy
          min(x.value(v), dy)

    elif skippable.len == 0 and always.len <= 2 and not subtracting:
      if always.len == 1:
        let a = always[0]
        f = proc(p: Pt): Float = a.value(p.vec)
      else:
        let (a, b) = (always[0], always[1])
        f = proc(p: Pt): Float = min(a.value(p.vec), b.value(p.vec))

    else:
      var cluster = c.clusterOf(skippable)
      if subtracting:
        f = proc(p: Pt): Float =
          let v = p.vec
          var m = base.value(v)
          for g in always: m = max(m, -g.value(v))
          if cluster.nodes.len > 0:
            # the removed shapes matter only where their minimum is below `-m`
            m = max(m, -clusterMin(cluster.addr, v, -m))
          m
      elif always.len > 0:
        let first = always[0]
        f = proc(p: Pt): Float =
          let v = p.vec
          var m = first.value(v)
          for i in 1..<always.len: m = min(m, always[i].value(v))
          if cluster.nodes.len > 0: m = min(m, clusterMin(cluster.addr, v, m))
          m
      else:
        f = proc(p: Pt): Float = clusterMin(cluster.addr, p.vec, Float(Inf))

  of saIntersection:
    # nothing can be skipped here: the bigger of the values wins, and the bounds of an
    # intersection are smaller than the bounds of its shapes
    let kids = n.operands.mapIt(c.operand(it))
    if kids.len == 2:
      let (a, b) = (kids[0], kids[1])
      f = proc(p: Pt): Float = max(a.value(p.vec), b.value(p.vec))
    else:
      f = proc(p: Pt): Float =
        var m = kids[0].value(p.vec)
        for i in 1..<kids.len:
          m = max(m, kids[i].value(p.vec))
        m

  of saXor:
    # each operand is computed once
    let
      a = c.operand(n.a)
      b = c.operand(n.b)
    f = proc(p: Pt): Float =
      let
        v = p.vec
        da = a.value(v)
        db = b.value(v)
      max(min(da, db), -max(da, db))

  of saDisplace:
    let
      a = c.operand(n.a)
      b = c.operand(n.b)
    f = proc(p: Pt): Float = a.value(p.vec) + b.value(p.vec)

  of saSmoothUnion, saSmoothSubtraction:
    # `b` is at least the distance to its bounds, and it does not affect the result
    # where it is further than the transition of `k` from `a`
    let
      a = c.operand(n.a)
      b = c.operand(n.b)
      k4 = n.k * 4
      skipB = c.options.prune and n.b.prunable and n.b.evalCost > 2 * testCost
      subtracting = n.kind == saSmoothSubtraction
      (bmin, bmax) = (n.b.bmin, n.b.bmax)
    f = proc(p: Pt): Float =
      let
        v = p.vec
        da = a.value(v)
      if skipB:
        # union: `b` matters only where `b < a + 4k`, subtraction: where `b < -a + 4k`
        let t = (if subtracting: -da + k4 else: da + k4)
        let test = v.boxTest(bmin, bmax)
        if test.outside and test.d2 >= t*t: return da
      let db = b.value(v)
      if subtracting:
        let h = max(k4 - abs(-da - db), Float(0))
        -min(-da, db) + h*h*0.25/k4
      else:
        let h = max(k4 - abs(da - db), Float(0))
        min(da, db) - h*h*0.25/k4

  of saSmoothIntersection:
    # nothing can be skipped here: like in an intersection, the bigger of the two values wins
    let
      a = c.operand(n.a)
      b = c.operand(n.b)
      k4 = n.k * 4
    f = proc(p: Pt): Float =
      let
        da = a.value(p.vec)
        db = b.value(p.vec)
        h = max(k4 - abs(-da + db), Float(0))
      -min(-da, -db) + h*h*0.25/k4

  when Pt is V:
    c.fns[n] = f
  result = f


#endregion


#region optimize


proc optimizeImpl[V, S, P](sdf: S, options: SdfOptOptions, info: var SdfOptInfo): S =
  info = SdfOptInfo()

  let source = sdf.toAst
  info.sourceNodes = source.nodeCount
  if source.kind == saLeaf:
    # a single primitive or custom function, nothing to optimize
    info.nodes = info.sourceNodes
    return sdf

  let nm = Normalizer[V, S]()
  let root = nm.norm(source)
  info.nodes = root.nodeCount
  if root.kind == saLeaf:
    # the tree simplified to a single shape
    return root.sdf

  var visited = initHashSet[SdfAst[V, S]]()
  root.markPrunable(visited)
  visited = initHashSet[SdfAst[V, S]]()   # counting needs an empty set of visited nodes
  info.prunableNodes = root.countPrunable(visited)
  visited = initHashSet[SdfAst[V, S]]()
  var uses: CountTable[SdfAst[V, S]]
  root.countUses(visited, uses)
  for count in uses.values:
    if count > 1: inc info.sharedNodes

  let compiler = Compiler[V, S](options: options)
  let dist: proc(p: P): Float {.closure.} = compile[P, V, S](compiler, root)
  info.clusters = compiler.clusters

  when S is Sdf3:
    Sdf3(dist: dist, bounds3: sdf.bounds3, ast: root, lowerBound: sdf.lowerBound)
  else:
    Sdf2(dist: dist, bounds2: sdf.bounds2, ast: root, lowerBound: sdf.lowerBound)


proc optimize*(
  sdf: Sdf3, options: SdfOptOptions = SdfOptOptions(),
): Sdf3 {.aliases: [optimized].} =
  ## returns the same shape with a distance function compiled from the simplified syntax tree
  ## (see the module description)
  var info: SdfOptInfo
  optimizeImpl[V3, Sdf3, Point3](sdf, options, info)

proc optimize*(
  sdf: Sdf2, options: SdfOptOptions = SdfOptOptions(),
): Sdf2 {.aliases: [optimized].} =
  ## returns the same shape with a distance function compiled from the simplified syntax tree
  ## (see the module description)
  var info: SdfOptInfo
  optimizeImpl[V2, Sdf2, Point2](sdf, options, info)

proc optimize*(
  sdf: Sdf3, info: var SdfOptInfo, options: SdfOptOptions = SdfOptOptions(),
): Sdf3 =
  ## `optimize` that also reports what was done
  optimizeImpl[V3, Sdf3, Point3](sdf, options, info)

proc optimize*(
  sdf: Sdf2, info: var SdfOptInfo, options: SdfOptOptions = SdfOptOptions(),
): Sdf2 =
  ## `optimize` that also reports what was done
  optimizeImpl[V2, Sdf2, Point2](sdf, options, info)
