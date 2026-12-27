import std/[math, hashes, sets, strutils]
import ../core/[vectors, points, bounds2, bounds3]
import ./[common]


## Syntax trees of SDF functions.
##
## Every operator puts an `SdfAst` node on top of the trees of its operands, so an SDF is a tree
## of operators with primitives (opaque `dist` closures) as leaves. The same tree can be shared
## by several places of a bigger tree, making it a DAG.
##
## This module provides the node constructors used by the operators, bounds handling, printing
## and structural comparison of nodes; `optimize.nim` simplifies and compiles the trees.


#region bounds


proc boundsOf*(s: Sdf2): Bounds2 = s.bounds2
proc boundsOf*(s: Sdf3): Bounds3 = s.bounds3

proc withBounds*(n: SdfAst2, b: Bounds2): SdfAst2 =
  n.bounded = b.isKnown
  if n.bounded:
    n.bmin = b.min.V2
    n.bmax = b.max.V2
  n

proc withBounds*(n: SdfAst3, b: Bounds3): SdfAst3 =
  n.bounded = b.isKnown
  if n.bounded:
    n.bmin = b.min.V3
    n.bmax = b.max.V3
  n


#endregion


#region constructing nodes


proc toAst*(s: Sdf2): SdfAst2 =
  ## tree of the shape; primitives and custom functions become leaves
  if s.ast != nil: s.ast
  else: SdfAst2(kind: saLeaf, sdf: s).withBounds(s.bounds2)

proc toAst*(s: Sdf3): SdfAst3 =
  ## tree of the shape; primitives and custom functions become leaves
  if s.ast != nil: s.ast
  else: SdfAst3(kind: saLeaf, sdf: s).withBounds(s.bounds3)

proc toAst*[V, S](n: SdfAst[V, S]): SdfAst[V, S] = n
  ## a node is a tree of its own


proc unionAst*[A, B](a, b: A, bounds: B): typeof(a.toAst) =
  ## `min(a, b)`
  typeof(a.toAst)(kind: saUnion, a: a.toAst, b: b.toAst).withBounds(bounds)

proc subtractionAst*[A, B](a, b: A, bounds: B): typeof(a.toAst) =
  ## `a` with `b` removed
  typeof(a.toAst)(kind: saSubtraction, a: a.toAst, children: @[b.toAst]).withBounds(bounds)

proc intersectionAst*[A, B](a, b: A, bounds: B): typeof(a.toAst) =
  ## `max(a, b)`
  typeof(a.toAst)(kind: saIntersection, a: a.toAst, b: b.toAst).withBounds(bounds)

proc xorAst*[A, B](a, b: A, bounds: B): typeof(a.toAst) =
  ## `max(min(a, b), -max(a, b))`
  typeof(a.toAst)(kind: saXor, a: a.toAst, b: b.toAst).withBounds(bounds)

proc smoothUnionAst*[A, B](a, b: A, k: Float, bounds: B): typeof(a.toAst) =
  typeof(a.toAst)(kind: saSmoothUnion, a: a.toAst, b: b.toAst, k: k).withBounds(bounds)

proc smoothSubtractionAst*[A, B](a, b: A, k: Float, bounds: B): typeof(a.toAst) =
  typeof(a.toAst)(kind: saSmoothSubtraction, a: a.toAst, b: b.toAst, k: k).withBounds(bounds)

proc smoothIntersectionAst*[A, B](a, b: A, k: Float, bounds: B): typeof(a.toAst) =
  typeof(a.toAst)(kind: saSmoothIntersection, a: a.toAst, b: b.toAst, k: k).withBounds(bounds)


proc elongateAst*[A, V, B](a: A, halfSize: V, bounds: B): typeof(a.toAst) =
  typeof(a.toAst)(kind: saElongate, a: a.toAst, halfSize: halfSize).withBounds(bounds)

proc elongateExactAst*[A](a: A, halfSize: V3, bounds: Bounds3): typeof(a.toAst) =
  typeof(a.toAst)(kind: saElongateExact, a: a.toAst, halfSize: halfSize).withBounds(bounds)

proc roundAst*[A, B](a: A, radius: Float, bounds: B): typeof(a.toAst) =
  typeof(a.toAst)(kind: saRound, a: a.toAst, k: radius).withBounds(bounds)

proc onionAst*[A, B](a: A, thickness: Float, bounds: B): typeof(a.toAst) =
  typeof(a.toAst)(kind: saOnion, a: a.toAst, k: thickness).withBounds(bounds)


proc translateAst*[A, V, B](a: A, offset: V, bounds: B): typeof(a.toAst) =
  typeof(a.toAst)(kind: saTranslate, a: a.toAst, offset: offset).withBounds(bounds)

proc rotateAst*[A](a: A, around: V2, angle: Float, bounds: Bounds2): typeof(a.toAst) =
  typeof(a.toAst)(kind: saRotate, a: a.toAst, center: around, axis: v2(), angle: angle)
    .withBounds(bounds)

proc rotateAst*[A](a: A, around: V3, axis: V3, angle: Float, bounds: Bounds3): typeof(a.toAst) =
  typeof(a.toAst)(kind: saRotate, a: a.toAst, center: around, axis: axis, angle: angle)
    .withBounds(bounds)

proc transformAst*[A](a: A, cs: Placement, bounds: Bounds3): typeof(a.toAst) =
  typeof(a.toAst)(kind: saTransform, a: a.toAst, cs: cs).withBounds(bounds)

proc scaleAst*[A, B](a: A, factor: Float, bounds: B): typeof(a.toAst) =
  typeof(a.toAst)(kind: saScale, a: a.toAst, factor: factor).withBounds(bounds)


proc symAst*[A, B](a: A, axes: set[SdfAxis], bounds: B): typeof(a.toAst) =
  typeof(a.toAst)(kind: saSym, a: a.toAst, axes: axes).withBounds(bounds)

proc repetitionAst*[A, V, B](a: A, spacing: V, bounds: B): typeof(a.toAst) =
  typeof(a.toAst)(kind: saRepetition, a: a.toAst, spacing: spacing).withBounds(bounds)

proc limitedRepetitionAst*[A, V, B](a: A, spacing, limit: V, bounds: B): typeof(a.toAst) =
  typeof(a.toAst)(kind: saLimitedRepetition, a: a.toAst, spacing: spacing, limit: limit)
    .withBounds(bounds)


proc displaceAst*[A](a, b: A, bounds: Bounds3): typeof(a.toAst) =
  typeof(a.toAst)(kind: saDisplace, a: a.toAst, b: b.toAst).withBounds(bounds)

proc twistAst*[A](a: A, k: Float, bounds: Bounds3): typeof(a.toAst) =
  typeof(a.toAst)(kind: saTwist, a: a.toAst, k: k).withBounds(bounds)

proc bendAst*[A](a: A, k: Float, bounds: Bounds3): typeof(a.toAst) =
  typeof(a.toAst)(kind: saBend, a: a.toAst, k: k).withBounds(bounds)


proc extrusionAst*(a: Sdf2 | SdfAst2, halfHeight: Float, bounds: Bounds3): SdfAst3 =
  ## the 2D shape extruded along Z
  SdfAst3(kind: saExtrusion, shape2: a.toAst, amount: halfHeight).withBounds(bounds)

proc revolutionAst*(a: Sdf2 | SdfAst2, offset: Float, bounds: Bounds3): SdfAst3 =
  ## the 2D shape revolved around the Y axis
  SdfAst3(kind: saRevolution, shape2: a.toAst, amount: offset).withBounds(bounds)


#endregion


#region comparing nodes


proc hash*[V, S](n: SdfAst[V, S]): Hash =
  ## identity hash of a node
  hash(cast[pointer](n))


proc operands*[V, S](n: SdfAst[V, S]): seq[SdfAst[V, S]] =
  ## operands of a union or an intersection: `children` for the flat nodes made
  ## by `optimize`, `a` and `b` for the nodes made by the two-operand operators
  if n.children.len > 0: n.children
  elif n.b != nil: @[n.a, n.b]
  else: @[]

template withOperands*[V, S](n: SdfAst[V, S], op: untyped) =
  ## runs `op` for every operand of the node (the operand is `kid` inside `op`),
  ## except the 2D shape of an extrusion or a revolution: it has another type
  case n.kind
  of saUnion, saIntersection:
    for kid {.inject.} in n.operands: op
  of saSubtraction:
    block:
      let kid {.inject.} = n.a
      op
    for kid {.inject.} in n.children: op
  of saXor, saDisplace, saSmoothUnion, saSmoothSubtraction, saSmoothIntersection:
    block:
      let kid {.inject.} = n.a
      op
    block:
      let kid {.inject.} = n.b
      op
  of saExtrusion, saRevolution, saLeaf:
    discard
  else:
    block:
      let kid {.inject.} = n.a
      op


proc hashVec[V](v: V): Hash =
  result = hash(v.x.float) !& hash(v.y.float)
  when V is GVec3:
    result = result !& hash(v.z.float)


proc hashAst*[V, S](n: SdfAst[V, S]): Hash =
  ## structural hash agreeing with `sameAst`: equal nodes have equal hashes.
  ## Operands contribute their identity, so structural comparison needs trees with shared nodes
  result = hash(n.kind)
  case n.kind
  of saLeaf:
    result = result !& hash(n.sdf.lowerBound) !& hash(n.bounded) !& hashVec(n.bmin) !& hashVec(n.bmax)
  of saUnion, saIntersection:
    for c in n.operands: result = result !& hash(c)
  of saSubtraction:
    result = result !& hash(n.a)
    for c in n.children: result = result !& hash(c)
  of saXor, saDisplace:
    result = result !& hash(n.a) !& hash(n.b)
  of saSmoothUnion, saSmoothSubtraction, saSmoothIntersection:
    result = result !& hash(n.a) !& hash(n.b) !& hash(n.k)
  of saTranslate:
    result = result !& hash(n.a) !& hashVec(n.offset)
  of saRotate:
    result = result !& hash(n.a) !& hashVec(n.center) !& hashVec(n.axis) !& hash(n.angle)
  of saScale:
    result = result !& hash(n.a) !& hash(n.factor)
  of saTransform:
    result = result !& hash(n.a) !& hashVec(n.cs.pos.V3) !& hashVec(n.cs.axisX.V3) !&
      hashVec(n.cs.axisY.V3) !& hashVec(n.cs.axisZ.V3)
  of saSym:
    result = result !& hash(n.a) !& hash(n.axes)
  of saElongate, saElongateExact:
    result = result !& hash(n.a) !& hashVec(n.halfSize)
  of saRepetition, saLimitedRepetition:
    result = result !& hash(n.a) !& hashVec(n.spacing) !& hashVec(n.limit)
  of saTwist, saBend, saRound, saOnion:
    result = result !& hash(n.a) !& hash(n.k)
  of saExtrusion, saRevolution:
    result = result !& hash(n.shape2) !& hash(n.amount)


proc sameAst*[V, S](x, y: SdfAst[V, S]): bool =
  ## returns true if the nodes define the same function:
  ## same operator, same parameters and equal operands (primitives are compared by identity)
  if x == y: return true
  if x == nil or y == nil or x.kind != y.kind: return false
  case x.kind
  of saLeaf:
    x.sdf == y.sdf
  of saUnion, saIntersection:
    x.operands.len == y.operands.len and x.operands == y.operands
  of saSubtraction:
    x.a == y.a and x.children.len == y.children.len and x.children == y.children
  of saXor, saDisplace:
    x.a == y.a and x.b == y.b
  of saSmoothUnion, saSmoothSubtraction, saSmoothIntersection:
    x.a == y.a and x.b == y.b and x.k == y.k
  of saTranslate:
    x.a == y.a and x.offset == y.offset
  of saRotate:
    x.a == y.a and x.center == y.center and x.axis == y.axis and x.angle == y.angle
  of saScale:
    x.a == y.a and x.factor == y.factor
  of saTransform:
    x.a == y.a and x.cs.pos.V3 == y.cs.pos.V3 and x.cs.axisX.V3 == y.cs.axisX.V3 and
      x.cs.axisY.V3 == y.cs.axisY.V3 and x.cs.axisZ.V3 == y.cs.axisZ.V3
  of saSym:
    x.a == y.a and x.axes == y.axes
  of saElongate, saElongateExact:
    x.a == y.a and x.halfSize == y.halfSize
  of saRepetition, saLimitedRepetition:
    x.a == y.a and x.spacing == y.spacing and x.limit == y.limit
  of saTwist, saBend, saRound, saOnion:
    x.a == y.a and x.k == y.k
  of saExtrusion, saRevolution:
    x.shape2 == y.shape2 and x.amount == y.amount


proc countNodes[V, S](n: SdfAst[V, S], visited: var HashSet[SdfAst[V, S]]): int =
  if n == nil or n in visited: return 0
  visited.incl n
  result = 1
  case n.kind
  of saExtrusion, saRevolution:
    var visited2 = initHashSet[SdfAst2]()
    result += n.shape2.countNodes(visited2)
  else:
    n.withOperands: result += kid.countNodes(visited)


proc nodeCount*[V, S](n: SdfAst[V, S]): int =
  ## number of different nodes in the tree
  var visited: HashSet[SdfAst[V, S]]
  n.countNodes(visited)


#endregion


#region printing


proc axesStr(axes: set[SdfAxis]): string =
  for a in axes:
    if result.len > 0: result.add ", "
    result.add case a
      of axX: "x"
      of axY: "y"
      of axZ: "z"


proc vecStr[V](v: V): string =
  when V is GVec2: "(" & $v.x & ", " & $v.y & ")"
  else: "(" & $v.x & ", " & $v.y & ", " & $v.z & ")"


proc label[V, S](n: SdfAst[V, S]): string =
  result = case n.kind
  of saLeaf: "leaf"
  of saTranslate: "translate " & vecStr(n.offset)
  of saRotate: "rotate " & $n.angle
  of saScale: "scale " & $n.factor
  of saTransform: "transform"
  of saSym: "sym " & n.axes.axesStr
  of saElongate: "elongate " & vecStr(n.halfSize)
  of saElongateExact: "elongateExact " & vecStr(n.halfSize)
  of saRepetition: "repetition " & vecStr(n.spacing)
  of saLimitedRepetition: "limitedRepetition " & vecStr(n.spacing) & " " & vecStr(n.limit)
  of saTwist: "twist " & $n.k
  of saBend: "bend " & $n.k
  of saExtrusion: "extrusion " & $n.amount
  of saRevolution: "revolution " & $n.amount
  of saRound: "round " & $n.k
  of saOnion: "onion " & $n.k
  of saUnion: "union"
  of saSubtraction: "subtraction"
  of saIntersection: "intersection"
  of saXor: "xor"
  of saSmoothUnion: "smoothUnion " & $n.k
  of saSmoothSubtraction: "smoothSubtraction " & $n.k
  of saSmoothIntersection: "smoothIntersection " & $n.k
  of saDisplace: "displace"


proc write[V, S](n: SdfAst[V, S], s: var string, indent: int) =
  s.add repeat(' ', indent)
  s.add n.label
  if n.prunable: s.add " *"
  s.add '\n'
  let childIndent = indent + 2
  case n.kind
  of saExtrusion, saRevolution:
    n.shape2.write(s, childIndent)
  of saLeaf:
    discard
  else:
    n.withOperands: kid.write(s, childIndent)


proc `$`*[V, S](n: SdfAst[V, S]): string =
  ## multiline representation of the tree, one node per line;
  ## `*` marks nodes that `optimize` may skip when they are too far from the point
  if n == nil: return "nil"
  n.write(result, 0)
  result.setLen(result.len - 1)


#endregion
