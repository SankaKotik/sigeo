import std/[unittest, math, random, strutils, tables]
import sigeo/[core, sdf]


proc meshVolume(grid: Grid3): Float =
  ## volume enclosed by a closed, outward-oriented mesh (origin can be anywhere)
  for i in countup(0, grid.indices.high - 2, 3):
    let
      a = grid.points[grid.indices[i]].V3
      b = grid.points[grid.indices[i + 1]].V3
      c = grid.points[grid.indices[i + 2]].V3
    result += a.dot(b.cross(c)) / 6

proc isWatertight(grid: Grid3): bool =
  ## every mesh edge is shared by exactly two triangles
  var edges: CountTable[(int32, int32)]
  for i in 0..<grid.indices.len:
    let
      a = grid.indices[i]
      b = grid.indices[(i + 1) mod 3 + i div 3 * 3]
    edges.inc (min(a, b), max(a, b))
  for _, count in edges:
    if count != 2: return false
  true


proc sameFn(a, b: Sdf3Func): bool = a == b
proc sameFn(a, b: Sdf2Func): bool = a == b
  ## the distance functions are the same closure (comparing them inside `check` would make
  ## unittest print the closures, which does not terminate)

const tol = when Float is float32: 1e-4 else: 1e-9
  ## tolerance of the comparisons: rounding errors of the floating point type used

proc close(a, b: Float): bool =
  ## equal up to rounding errors
  a == b or (a - b).abs <= tol * max(1.0, max(a.abs, b.abs))


proc distanceTo(b: Bounds3, p: Point3): Float =
  vmax(vmax(b.min.V3 - p.V3, p.V3 - b.max.V3), Float(0)).length

proc distanceTo(b: Bounds2, p: Point2): Float =
  vmax(vmax(b.min.V2 - p.V2, p.V2 - b.max.V2), Float(0)).length


type
  Counter = ref object
    n: int

proc tracer(radius: Float, calls: Counter): Sdf3 =
  ## a sphere that counts its evaluations; every tracer is a different function
  ## (the radius is captured, so the closures are not equal)
  let half = v3(radius)
  sdf3(
    dist = proc(p: Point3): Float =
      inc calls.n
      p.V3.length - radius,
    bounds = bounds3((-half).toPoint, half.toPoint),
  )

proc pricey(s: Sdf3): Sdf3 =
  ## the same shape with a function that takes more time to evaluate (four rotations
  ## that cancel each other), so that skipping it saves more than a test of its bounds costs;
  ## quarter turns around the Z axis keep the bounds of a box unchanged
  result = s
  for angle in [Pi/2, -Pi/2, Pi/2, -Pi/2]:
    result = result.opRotate(p3(0, 0, 0), v3(0, 0, 1).NormalVec3, angle)

proc priceyTree(indent: int): string =
  ## how `pricey` is printed when it is applied to a primitive
  for i in 0..3:
    let angle = (if i mod 2 == 0: -Pi/2 else: Pi/2).Float
    result.add " ".repeat(indent + 2 * i) & "rotate " & $angle & " *\n"
  result.add " ".repeat(indent + 8) & "leaf *"

proc tracer2(radius: Float, calls: Counter): Sdf2 =
  let half = v2(radius)
  sdf2(
    dist = proc(p: Point2): Float =
      inc calls.n
      p.V2.length - radius,
    bounds = bounds2((-half).toPoint, half.toPoint),
  )


var rng = initRand(7)
proc unit(rng: var Rand): Float = rng.rand(1.0).Float
proc unit3(rng: var Rand): V3 = v3(rng.unit, rng.unit, rng.unit)
proc unit2(rng: var Rand): V2 = v2(rng.unit, rng.unit)

let
  sphere = sdSphere(p3(0, 0, 0), 1)
  box = sdBox(p3(1.5, 0, 0), v3(1, 0.5, 0.5))
  other = sdSphere(p3(-2, 0.5, 0.5), 0.7)
  circle = sdCircle(p2(0, 0), 1)
  rect = sdBox(p2(1.5, 0), v2(1, 0.5))
  disk = sdCircle(p2(-2, 0.5), 0.7)

proc checkSame(s, optimized: Sdf3, sample: Bounds3, points = 600) =
  ## the optimized function returns the same values in `sample` and around it
  let size = sample.max.V3 - sample.min.V3
  for i in 0..<points:
    let p = (sample.min.V3 - size + rng.unit3() * size * 3).toPoint
    let
      a = s.dist(p)
      b = optimized.dist(p)
    check close(a, b)
    check (a < 0) == (b < 0)
    check (a > 0) == (b > 0)
  let center = sample.center
  check close(s.dist(center), optimized.dist(center))
  check optimized.bounds3.min == s.bounds3.min
  check optimized.bounds3.max == s.bounds3.max

proc checkSame(s, optimized: Sdf2, sample: Bounds2, points = 600) =
  let size = sample.max.V2 - sample.min.V2
  for i in 0..<points:
    let p = (sample.min.V2 - size + rng.unit2() * size * 3).toPoint
    let
      a = s.dist(p)
      b = optimized.dist(p)
    check close(a, b)
    check (a < 0) == (b < 0)
    check (a > 0) == (b > 0)
  check close(s.dist(sample.center), optimized.dist(sample.center))
  check optimized.bounds2.min == s.bounds2.min
  check optimized.bounds2.max == s.bounds2.max


suite "sdf optimize: same function":
  test "3D operators":
    let shapes: seq[tuple[name: string, sdf: Sdf3, sample: Bounds3]] = @[
      ("union", sphere.opUnion(box), bounds3(p3(-1.5, -1.5, -1.5), p3(3, 1.5, 1.5))),
      ("union of three", sphere.opUnion(box).opUnion(other), bounds3(p3(-3, -1, -1), p3(3, 1, 1))),
      ("subtraction", sphere.opSubtraction(box), sphere.bounds3),
      ("subtraction of two", other.opSubtraction(box).opSubtraction(sphere), other.bounds3),
      ("intersection", sphere.opIntersection(box), sphere.bounds3),
      ("intersection of three", sphere.opIntersection(box).opIntersection(other), sphere.bounds3),
      ("xor", sphere.opXor(box), sphere.bounds3 + box.bounds3),
      ("smooth union", sphere.opSmoothUnion(box, 0.5), bounds3(p3(-2, -2, -2), p3(3.5, 2, 2))),
      ("smooth subtraction", sphere.opSmoothSubtraction(box, 0.3), sphere.bounds3.expanded(0.3)),
      ("smooth intersection", sphere.opSmoothIntersection(box, 0.3), sphere.bounds3),
      ("elongate", box.opElongate(v3(0, 2, 0)), box.bounds3.expanded(v3(0, 2, 0))),
      ("exact elongate", box.opElongateExact(v3(0, 1, 0.5)), box.bounds3.expanded(v3(0, 1, 0.5))),
      ("round", box.opRound(0.2), box.bounds3.expanded(0.2)),
      ("onion", box.opOnion(0.2), box.bounds3.expanded(0.2)),
      ("translate", box.opTranslate(v3(1, 2, 3)), box.bounds3.shifted(v3(1, 2, 3))),
      ("rotate", box.opRotate(p3(0.5, 0, 0), v3(0.3, 0.5, 0.8).normal, 0.7), bounds3(p3(-1, -1.5, -1.5), p3(3, 1.5, 1.5))),
      ("rotate around origin", box.opRotate(p3(0, 0, 0), v3(0, 0, 1).NormalVec3, Pi/4), bounds3(p3(-1.5, -2, -1), p3(3, 2, 1))),
      ("scale", box.opScale(2.5), box.bounds3.scaled(2.5)),
      ("transform", box.opTransform(placement(v3(0.2, 1, 0.4).normal, p3(0.5, -0.3, 0.2))), bounds3(p3(-2, -2, -2), p3(3, 2, 2))),
      ("sym x", box.opSymX, box.bounds3),
      ("sym y", box.opSymY, box.bounds3),
      ("sym z", box.opSymZ, box.bounds3),
      ("sym xz", box.opSymXZ, box.bounds3),
      ("sym xy", other.opSymX.opSymY, bounds3(p3(-3, -1.5, -0.5), p3(3, 1.5, 0.5))),
      ("sym xy of union", other.opUnion(box).opSymY.opSymX, bounds3(p3(-3, -1.5, -1), p3(3, 1.5, 1))),
      ("repetition", sphere.opRepetition(v3(3, 0, 3)), bounds3(p3(-5, -2, -5), p3(5, 2, 5))),
      ("limited repetition", sphere.opLimitedRepetition(v3(2, 2, 0), v3(2, 1, 0)), sphere.bounds3.expanded(v3(4, 2, 0))),
      ("displace", box.opDisplace(proc(p: Point3): Float = 0.1 * (p.x * 8).sin * (p.y * 8).sin * (p.z * 8).sin), bounds3(p3(-1, -1, -1), p3(4, 1.5, 1.5))),
      ("displace with a shape", box.opDisplace(sdSphere(p3(0, 0, 0), 2)), bounds3(p3(-1, -1, -1), p3(4, 1.5, 1.5))),
      ("twist", box.opTwist(1.5), bounds3(p3(-2, -2, -2), p3(2, 2, 2))),
      ("bend", box.opCheapBend(0.5), bounds3(p3(-3, -3, -3), p3(3, 3, 3))),
      ("extrusion", circle.opExtrusion(0.3), bounds3(p3(-1, -1, -1), p3(1, 1, 1))),
      ("revolution", sdCircle(p2(1, 0), 0.5).opRevolution(0), bounds3(p3(-2, -2, -2), p3(2, 2, 2))),
      ("revolved sketch", circle.opSubtraction(rect).opRound(0.1).opRevolution(0.5), bounds3(p3(-3, -2, -3), p3(3, 2, 3))),
      ("round of union of subtraction and intersection",
        sphere.opSubtraction(other).opUnion(sphere.opIntersection(box)).opRound(0.1),
        bounds3(p3(-1.5, -1.5, -1.5), p3(2.5, 1.5, 1.5))),
      ("extruded rounded sketch with holes",
        circle.opSubtraction(rect).opUnion(disk.opRound(0.1)).opExtrusion(0.5),
        bounds3(p3(-3, -2, -2), p3(3, 2, 2))),
    ]
    for (name, shape, sample) in shapes:
      var info: SdfOptInfo
      let optimized = shape.optimize(info)
      check optimized.ast != nil
      checkSame(shape, optimized, sample)
      # optimizing an already optimized shape changes nothing
      let again = optimized.optimize
      for i in 0..<100:
        let size = sample.max.V3 - sample.min.V3
        let p = (sample.min.V3 + rng.unit3() * size).toPoint
        check close(optimized.dist(p), again.dist(p))

  test "3D operators without pruning":
    let shapes = [
      sphere.opUnion(box).opUnion(other),
      sphere.opSubtraction(box).opSubtraction(other),
      sphere.opSmoothUnion(box, 0.5),
      circle.opSubtraction(rect).opExtrusion(0.4),
    ]
    for shape in shapes:
      checkSame(shape, shape.optimize(SdfOptOptions(prune: false)), shape.bounds3.expanded(1))

  test "2D operators":
    let shapes: seq[tuple[name: string, sdf: Sdf2, sample: Bounds2]] = @[
      ("union", circle.opUnion(rect), bounds2(p2(-1.5, -1.5), p2(3, 1.5))),
      ("union of three", circle.opUnion(rect).opUnion(disk), bounds2(p2(-3, -1), p2(3, 1))),
      ("subtraction", circle.opSubtraction(rect), circle.bounds2),
      ("subtraction of two", disk.opSubtraction(rect).opSubtraction(circle), disk.bounds2),
      ("intersection", circle.opIntersection(rect), circle.bounds2),
      ("xor", circle.opXor(rect), circle.bounds2 + rect.bounds2),
      ("smooth union", circle.opSmoothUnion(rect, 0.5), bounds2(p2(-2, -2), p2(3.5, 2))),
      ("smooth subtraction", circle.opSmoothSubtraction(rect, 0.3), circle.bounds2.expanded(0.3)),
      ("smooth intersection", circle.opSmoothIntersection(rect, 0.3), circle.bounds2),
      ("elongate", rect.opElongate(v2(0, 2)), rect.bounds2.expanded(v2(0, 2))),
      ("round", rect.opRound(0.2), rect.bounds2.expanded(0.2)),
      ("onion", circle.opOnion(0.2), circle.bounds2.expanded(0.2)),
      ("translate", rect.opTranslate(v2(1, -2)), rect.bounds2.shifted(v2(1, -2))),
      ("rotate", rect.opRotate(p2(0.5, 0), 0.7), bounds2(p2(-1, -2), p2(2, 2))),
      ("scale", rect.opScale(2.5), rect.bounds2.scaled(2.5)),
      ("sym x", rect.opSymX, rect.bounds2),
      ("sym y", rect.opSymY, rect.bounds2),
      ("sym xy", disk.opSymX.opSymY, bounds2(p2(-3, -1.5), p2(3, 1.5))),
      ("repetition", circle.opRepetition(v2(3, 3)), bounds2(p2(-5, -5), p2(5, 5))),
      ("limited repetition", circle.opLimitedRepetition(v2(2, 0), v2(2, 0)), circle.bounds2.expanded(v2(4, 0))),
      ("gasket",
        sdPolygon([p2(-2, -1), p2(0, -2), p2(2, -1), p2(2, 1), p2(0, 2), p2(-2, 1)]).opRound(0.3)
          .opSubtraction(circle).opSubtraction(disk.opSymX.opSymY),
        bounds2(p2(-3, -3), p2(3, 3))),
    ]
    for (name, shape, sample) in shapes:
      let optimized = shape.optimize
      check optimized.ast != nil
      checkSame(shape, optimized, sample)

  test "a single shape is left as is":
    for shape in [sphere, box, sdTorus(p3(0, 0, 0), 2, 0.5)]:
      let optimized = shape.optimize
      check sameFn(optimized.dist, shape.dist)
      check optimized.ast == nil
    check sameFn(circle.optimize.dist, circle.dist)

  test "a shape that is the same as its operand":
    let optimized = sphere.opTranslate(v3(0, 0, 0)).opRound(0).opScale(1).optimize
    check sameFn(optimized.dist, sphere.dist)

  test "rotate and transform are exact":
    let
      rotated = box.opRotate(p3(0.5, 0.2, -0.3), v3(0.3, 0.5, 0.8).normal, 0.7)
      placed = box.opTransform(placement(v3(0.2, 1, 0.4).normal, p3(0.5, -0.3, 0.2)))
      rotated2 = rect.opRotate(p2(0.5, 0.2), 0.7)
    for i in 0..<200:
      let p = (rng.unit3() * 8 - v3(4, 4, 4)).toPoint
      check rotated.optimize.dist(p) == rotated.dist(p)
      check placed.optimize.dist(p) == placed.dist(p)
    for i in 0..<200:
      let p = (rng.unit2() * 8 - v2(4, 4)).toPoint
      check rotated2.optimize.dist(p) == rotated2.dist(p)


suite "sdf optimize: simplification":
  test "flat boolean operations":
    let s = sphere.opUnion(box).opUnion(other).optimize
    check $s.ast == """
union *
  leaf *
  leaf *
  leaf *""".strip
    let t = sphere.opSubtraction(box).opSubtraction(other).optimize
    check $t.ast == """
subtraction *
  leaf *
  leaf *
  leaf *""".strip
    let u = sphere.opIntersection(box).opIntersection(other).optimize
    check $u.ast == "intersection\n  leaf *\n  leaf *\n  leaf *"

  test "boolean algebra":
    var info: SdfOptInfo
    let a = sphere.optimize(info)
    check info.nodes == 1
    check sameFn(a.dist, sphere.dist)

    check sphere.opUnion(sphere.opSubtraction(box)).optimize.dist == sphere.dist
    check sphere.opIntersection(sphere.opUnion(box)).optimize.dist == sphere.dist
    check sphere.opUnion(box).opUnion(sphere).optimize.ast.nodeCount == 3
    check sphere.opSubtraction(box).opSubtraction(sphere).optimize.ast.nodeCount == 3

    # a shape xor itself is empty: the function is non-negative everywhere
    let x = sphere.opXor(sphere).optimize
    check $x.ast == "onion 0.0 *\n  leaf *"
    for i in 0..<50:
      let p = (rng.unit3() * 6 - v3(3, 3, 3)).toPoint
      check x.dist(p) >= 0
      check close(x.dist(p), sphere.dist(p).abs)

    # a shape without itself is empty too
    let y = sphere.opSubtraction(sphere).optimize
    check $y.ast == "onion 0.0 *\n  leaf *"
    check close(y.dist(p3(0.2, 0.1, 0)), sphere.dist(p3(0.2, 0.1, 0)).abs)
    check sphere.opSubtraction(box).opSubtraction(sphere).optimize.ast.nodeCount == 3

    # the same shape used twice is one node
    check sameFn(sphere.opUnion(sphere).optimize.dist, sphere.dist)
    var info2: SdfOptInfo
    discard sdSphere(p3(0, 0, 0), 1).opUnion(sdSphere(p3(0, 0, 0), 1)).optimize(info2)
    check info2.nodes == 3  # primitives are compared by identity, not by parameters

  test "mirrors are merged":
    let s = disk.opSymX.opSymY.optimize
    check $s.ast == "sym x, y *\n  leaf *"
    # a mirror of a mirror across the same plane changes nothing: the sphere itself is returned
    check sphere.opSymX.opSymX.optimize.ast == nil
    check sameFn(sphere.opSymX.opSymX.optimize.dist, sphere.dist)
    # x, y, z and xz planes leave only the mirror across the y one
    check $sphere.opSymX.opSymY.opSymZ.opSymXZ.optimize.ast == "sym y *\n  leaf *"
    check circle.opSymX.opSymY.optimize.dist(p2(0.5, 0.5)) == circle.dist(p2(0.5, 0.5))
    # the bounds of a mirrored shape cover its reflection too
    let reflected = disk.opSymX.bounds2
    check close(reflected.min.x, -2.7) and close(reflected.max.x, 2.7)
    let crossing = sdBox(p3(0.5, 0, 0), v3(1, 1, 1)).opSymX
    check crossing.bounds3 == bounds3(p3(-1.5, -1, -1), p3(1.5, 1, 1))
    check crossing.dist(p3(-1, 0, 0)) == -0.5

  test "smooth operations with a non-positive transition become plain ones":
    let s = sphere.opSmoothUnion(box, 0)
    check s.dist(p3(0, 0, 0)).isNaN  # `smoothMin` is not defined for `k = 0`
    let o = s.optimize
    for i in 0..<200:
      let p = (rng.unit3() * 8 - v3(4, 4, 4)).toPoint
      check o.dist(p) == sphere.opUnion(box).dist(p)
    check sphere.opSmoothSubtraction(box, -1).optimize.dist(p3(0, 0, 0)) == sphere.opSubtraction(box).dist(p3(0, 0, 0))
    check circle.opSmoothIntersection(rect, 0).optimize.dist(p2(0.5, 0)) == circle.opIntersection(rect).dist(p2(0.5, 0))

  test "operators that change nothing are removed":
    let s = sphere.opTranslate(v3(1, 0, 0)).opTranslate(v3(-1, 0, 0)).opScale(2).opScale(0.5)
      .opRound(0.3).opRound(-0.3).opElongate(v3(0, 0, 0)).optimize
    check $s.ast == """
round -0.3
  round 0.3 *
    scale 0.5 *
      scale 2.0 *
        translate (-1.0, 0.0, 0.0) *
          translate (1.0, 0.0, 0.0) *
            leaf *""".strip
    # a shrunk shape can return less than the distance to its bounds, so it is never skipped
    check s.ast.prunable == false and s.ast.a.prunable
    check sameFn(rect.opTranslate(v2(0, 0)).opRound(0).opElongate(v2(0, 0)).optimize.dist, rect.dist)
    check sameFn(circle.opScale(1).optimize.dist, circle.dist)


suite "sdf optimize: evaluations per point":
  test "xor computes each operand once":
    let calls = Counter()
    let s = tracer(1, calls).opXor(tracer(1, calls).opTranslate(v3(3, 0, 0)))
    for i in 0..<20:
      let p = (rng.unit3() * 8 - v3(4, 4, 4)).toPoint
      calls.n = 0
      discard s.dist(p)
      check calls.n == 4
      calls.n = 0
      discard s.optimize.dist(p)
      check calls.n == 2

  test "a shared subtree is one node of the tree":
    let calls = Counter()
    let a = tracer(1, calls)
    let s = a.opDisplace(a).optimize
    check s.ast.nodeCount == 2
    var info: SdfOptInfo
    discard a.opDisplace(a).optimize(info)
    check info.sharedNodes == 1
    for i in 0..<20:
      let p = (rng.unit3() * 4 - v3(2, 2, 2)).toPoint
      let expected = 2 * a.dist(p)
      calls.n = 0
      check s.dist(p) == expected
      check calls.n == 2  # like the original: the tree is shared, the value is not cached

  test "the same subtree under different transforms is not mixed up":
    let calls = Counter()
    let a = tracer(1, calls)
    let s = a.opUnion(a.opTranslate(v3(4, 0, 0))).opUnion(a.opTranslate(v3(-4, 0, 0))).optimize
    check s.dist(p3(0, 0, 0)) == -1
    check s.dist(p3(4, 0, 0)) == -1
    check s.dist(p3(-4, 0, 0)) == -1
    check s.dist(p3(2, 0, 0)) == 1
    check s.dist(p3(1, 0, 0)) == 0
    check s.dist(p3(8, 0, 0)) == 3
    check close(s.dist(p3(2, 3, 0)), sqrt(13.0) - 1)

  test "a far shape of a union is not evaluated":
    let calls = Counter()
    let
      s = pricey(tracer(1, calls)).opUnion(pricey(tracer(1, calls)).opTranslate(v3(6, 0, 0))).optimize
      reference = sdSphere(p3(0, 0, 0), 1).opUnion(sdSphere(p3(6, 0, 0), 1))
    # the nearer shape goes first, so the far one is skipped even inside the near one
    for (p, expected) in [(p3(0, 0, 0), 1), (p3(3, 0, 0), 1), (p3(6, 0, 0), 1), (p3(10, 0, 0), 1), (p3(2.5, 0, 0), 1)]:
      calls.n = 0
      let d = s.dist(p)
      check close(d, reference.dist(p))
      check calls.n == expected
    calls.n = 0
    discard s.dist(p3(0, 1.5, 0))
    check calls.n == 1
    # two cheap shapes are faster to evaluate than to test
    let cheap = tracer(1, calls).opUnion(tracer(1, calls).opTranslate(v3(6, 0, 0))).optimize
    for p in [p3(0, 0, 0), p3(10, 0, 0)]:
      calls.n = 0
      check close(cheap.dist(p), reference.dist(p))
      check calls.n == 2

  test "a far shape of a subtraction is not evaluated":
    let calls = Counter()
    let
      s = tracer(1, calls).opSubtraction(tracer(0.5, calls).opTranslate(v3(6, 0, 0))).optimize
      reference = sdSphere(p3(0, 0, 0), 1).opSubtraction(sdSphere(p3(6, 0, 0), 0.5))
    # an exact sphere stays exact; the subtraction is `max(a, -b)`
    for p in [p3(0, 0, 0), p3(0.5, 0, 0), p3(1.2, 0, 0), p3(3, 0, 0), p3(6, 0, 0), p3(2.5, 0, 3)]:
      calls.n = 0
      check s.dist(p) == reference.dist(p)
    calls.n = 0
    discard s.dist(p3(3, 3, 3))
    check calls.n == 1

  test "a far shape of a smooth union is not evaluated":
    let calls = Counter()
    let s = tracer(1, calls).opSmoothUnion(pricey(tracer(1, calls)).opTranslate(v3(6, 0, 0)), 0.5).optimize
    let reference = sdSphere(p3(0, 0, 0), 1).opSmoothUnion(sdSphere(p3(6, 0, 0), 1), 0.5)
    for i in 0..<200:
      let p = (rng.unit3() * 14 - v3(7, 7, 7)).toPoint
      calls.n = 0
      let d = s.dist(p)
      check close(d, reference.dist(p))
      # the second sphere is needed only where it is within the transition of the first one
      let
        da = p.V3.length - 1
        toBox = distanceTo(bounds3(p3(5, -1, -1), p3(7, 1, 1)), p)
      if toBox > 0 and toBox >= da + 2:
        check calls.n == 1
      else:
        check calls.n == 2
    calls.n = 0
    discard s.dist(p3(0, 0, 0))
    check calls.n == 1

  test "subtraction pruning keeps values exact near the surface":
    # a subtraction is not an exact SDF, so the optimized function may only skip
    # a shape where the skipped value cannot change the maximum
    let calls = Counter()
    let s = tracer(2, calls).opSubtraction(tracer(0.5, calls).opTranslate(v3(1, 0, 0))).optimize
    let reference = sdSphere(p3(0, 0, 0), 2).opSubtraction(sdSphere(p3(1, 0, 0), 0.5))
    for i in 0..<2000:
      let p = (rng.unit3() * 6 - v3(3, 3, 3)).toPoint
      check s.dist(p) == reference.dist(p)

  test "many shapes form a hierarchy of bounding boxes":
    let calls = Counter()
    var scene = tracer(0.3, calls).opTranslate(v3(0, 0, 0))
    for i in 1..<64:
      let p = v3((i mod 8).Float * 2, (i div 8).Float * 2, 0)
      scene = scene.opUnion(tracer(0.3, calls).opTranslate(p))
    var info: SdfOptInfo
    let s = scene.optimize(info)
    check info.nodes == 2 * 64
    check info.prunableNodes == 2 * 64
    check info.clusters > 0
    for i in 0..<64:
      let p = v3((i mod 8).Float * 2, (i div 8).Float * 2, 0)
      calls.n = 0
      check close(s.dist((p + v3(0.1, 0, 0)).toPoint), -0.2)
      # instead of 64 spheres only a handful near the point is evaluated
      check calls.n <= 6
    # and the function is still the same
    for i in 0..<200:
      let p = (v3(rng.unit(), rng.unit(), 0) * v3(18, 18, 1) - v3(1, 1, 0)).toPoint
      var nearest = Float(Inf)
      for j in 0..<64:
        let c = v3((j mod 8).Float * 2, (j div 8).Float * 2, 0)
        nearest = min(nearest, (p.V3 - c).length - 0.3)
      check close(s.dist(p), nearest)

  test "2D holes of a sketch are skipped":
    let calls = Counter()
    let
      hole = tracer2(0.2, calls).opTranslate(v2(1.5, 0))
      s = sdBox(p2(0, 0), v2(1, 1)).opSubtraction(hole).optimize
    check s.dist(p2(0, 0)) == -1
    check s.dist(p2(1.5, 0)) == 0.5  # the hole is outside of the box, so it changes nothing
    check close(s.dist(p2(0.95, 0)), -0.05)  # inside the box, away from the hole
    calls.n = 0
    discard s.dist(p2(-0.5, 0))
    check calls.n == 0
    calls.n = 0
    discard s.dist(p2(1.4, 0))
    check calls.n == 1
    # and the same through an extrusion
    let e = sdBox(p2(0, 0), v2(1, 1)).opSubtraction(hole).opExtrusion(0.5).optimize
    check close(e.dist(p3(1.5, 0, 0)), 0.5)
    check close(e.dist(p3(0.95, 0, 0)), -0.05)
    calls.n = 0
    discard e.dist(p3(-0.5, 0, 0))
    check calls.n == 0

  test "shapes that only bound the distance are never skipped":
    let calls = Counter()
    proc ellipsoid(center: Point3): Sdf3 = sdEllipsoid(center, v3(1, 0.6, 0.75))
    check sdEllipsoid(p3(0, 0, 0), v3(1, 0.6, 0.75)).lowerBound
    check sdTriPrism(p3(0, 0, 0), 1, 0.5).lowerBound
    check sdOctahedronBound(p3(0, 0, 0), 1).lowerBound
    check not sphere.lowerBound
    let
      s = pricey(tracer(1, calls)).opUnion(ellipsoid(p3(6, 0, 0))).optimize
      reference = sdSphere(p3(0, 0, 0), 1).opUnion(sdEllipsoid(p3(6, 0, 0), v3(1, 0.6, 0.75)))
    for i in 0..<200:
      let p = (rng.unit3() * 14 - v3(7, 7, 7)).toPoint
      calls.n = 0
      check close(s.dist(p), reference.dist(p))
      if p.V3.length < 1.5: check calls.n == 1
    # inside the ellipsoid the sphere is too far to matter, so it is skipped
    calls.n = 0
    discard s.dist(p3(7.5, 0, 0))
    check calls.n == 0
    # but the ellipsoid itself is evaluated even far away from everything
    calls.n = 0
    discard s.dist(p3(20, 20, 20))
    check close(s.dist(p3(20, 20, 20)), reference.dist(p3(20, 20, 20)))
    var info: SdfOptInfo
    discard s.optimize(info)
    check info.prunableNodes == 5  # the sphere with its four rotations, but not the ellipsoid

  test "a shrunk shape is never skipped":
    # a shrunk shape has a function that can return less than the distance to its bounds,
    # so `optimize` always evaluates it
    check sdSphere(p3(0, 0, 0), 1).opRound(-0.3).lowerBound
    check not sdSphere(p3(0, 0, 0), 1).opRound(0.3).lowerBound
    check sdSphere(p3(0, 0, 0), 1).opRound(-0.3).opRound(0.3).lowerBound  # stays conservative
    let calls = Counter()
    let
      shrunk = tracer(1, calls).opRound(-0.5)
      s = shrunk.opUnion(sdSphere(p3(6, 0, 0), 1)).optimize
      reference = sdSphere(p3(0, 0, 0), 1).opRound(-0.5).opUnion(sdSphere(p3(6, 0, 0), 1))
    var info: SdfOptInfo
    discard s.optimize(info)
    check info.prunableNodes == 2  # the sphere inside the rounding and the far sphere, not the rounding itself
    for i in 0..<200:
      let p = (rng.unit3() * 14 - v3(7, 7, 7)).toPoint
      calls.n = 0
      check close(s.dist(p), reference.dist(p))
      check calls.n == 1

  test "an intersection covered by one of its shapes is skipped":
    # `sphere ∩ plane` (a cut) has the bounds of the sphere and never returns less
    # than the sphere, so a union can skip it when the point is far from the sphere
    let calls = Counter()
    let
      cut = tracer(1, calls).opIntersection(sdPlane(p3(0, 0.5, 0), v3(0, -1, 0).NormalVec3))
      s = pricey(sdSphere(p3(0, 0, 0), 0.2)).opUnion(cut.opTranslate(v3(6, 0, 0))).optimize
      reference = sdSphere(p3(0, 0, 0), 0.2).opUnion(
        sdSphere(p3(0, 0, 0), 1).opIntersection(sdPlane(p3(0, 0.5, 0), v3(0, -1, 0).NormalVec3))
          .opTranslate(v3(6, 0, 0)))
    # the plane itself is unbounded and never skipped, the intersection is bounded by the sphere
    check $s.ast == ("union *\n" & priceyTree(2) &
      "\n  translate (6.0, 0.0, 0.0) *\n    intersection *\n      leaf *\n      leaf")
    for (p, expected) in [(p3(0, 0, 0), 0), (p3(6, 0.8, 0), 1), (p3(6, 0.3, 0), 1), (p3(3, 0, 0), 1)]:
      calls.n = 0
      check close(s.dist(p), reference.dist(p))
      check calls.n == expected
    # two shapes that overlap partly make an intersection smaller than both of them,
    # it is never skipped
    let partly = pricey(sdSphere(p3(0, 0, 0), 0.2)).opUnion(
      tracer(1, calls).opIntersection(sdBox(p3(0.5, 0, 0), v3(1, 1, 1))).opTranslate(v3(6, 0, 0))).optimize
    check $partly.ast == ("union\n" & priceyTree(2) &
      "\n  translate (6.0, 0.0, 0.0)\n    intersection\n      leaf *\n      leaf *")
    calls.n = 0
    discard partly.dist(p3(0, 0, 0))
    check calls.n == 1

suite "sdf optimize: primitives and their bounds":
  ## `optimize` skips a shape where the distance to its bounds is already not less than
  ## the values it is compared with, so the functions must never return less than that distance

  proc checkContract(name, details: string, ok: bool) =
    if not ok: echo name, ": ", details
    check ok

  proc checkBounds(name: string, s: Sdf3, exact = true) =
    ## `exact`: the function never returns less than the distance to the bounds,
    ## which is false for intersections (their bounds are smaller than the operands' ones)
    let b = s.bounds3
    if not b.isKnown: return
    let size = b.max.V3 - b.min.V3
    for i in 0..<2000:
      let p = (b.min.V3 - size + rng.unit3() * size * 3).toPoint
      let d = b.distanceTo(p)
      if d > 1e-6:
        let value = s.dist(p)
        checkContract name, "negative outside of the bounds at " & $p, value >= 0
        if not s.lowerBound and exact:
          checkContract name, $value & " < " & $d & " at " & $p, value >= d * (1 - tol) - tol

  proc checkBounds(name: string, s: Sdf2, exact = true) =
    let b = s.bounds2
    if not b.isKnown: return
    let size = b.max.V2 - b.min.V2
    for i in 0..<2000:
      let p = (b.min.V2 - size + rng.unit2() * size * 3).toPoint
      let d = b.distanceTo(p)
      if d > 1e-6:
        let value = s.dist(p)
        checkContract name, "negative outside of the bounds at " & $p, value >= 0
        if not s.lowerBound and exact:
          checkContract name, $value & " < " & $d & " at " & $p, value >= d * (1 - tol) - tol

  test "3D primitives":
    checkBounds "sphere", sdSphere(p3(1, 2, 3), 2)
    checkBounds "box", sdBox(p3(0, 0, 0), v3(1, 2, 3))
    checkBounds "round box", sdRoundBox(p3(0, 0, 0), v3(1, 1, 1), 0.5)
    checkBounds "box frame", sdBoxFrame(p3(0, 0, 0), v3(0.75, 0.5, 1), 0.22)
    checkBounds "torus", sdTorus(p3(0, 0, 0), 2, 0.5)
    checkBounds "capped torus", sdCappedTorus(p3(0, 0, 0), v2(0.5, 0.866), 2, 0.5)
    checkBounds "link", sdLink(p3(0, 0, 0), 1, 1.5, 0.4)
    checkBounds "capped cylinder", sdCappedCylinder(p3(0, 0, 0), 1, 2)
    checkBounds "cylinder between points", sdCappedCylinder(p3(0, 0, 0), p3(1, 4, 2), 1)
    checkBounds "cone", sdCone(p3(0, 3, 0), v2(0.45, 0.893), 1.7)
    checkBounds "hex prism", sdHexPrism(p3(0, 0, 0), 1, 0.5)
    checkBounds "capsule", sdCapsule(p3(0, 0, 0), p3(4, 1, 0), 1)
    checkBounds "vertical capsule", sdVerticalCapsule(p3(0, 0, 0), 1, 0.5)
    checkBounds "rounded cylinder", sdRoundedCylinder(p3(0, 0, 0), 1, 0.3, 1)
    checkBounds "capped cone", sdCappedCone(p3(0, 0, 0), 1, 1, 0.5)
    checkBounds "capped cone between points", sdCappedCone(p3(0, 0, 0), p3(0, 4, 0), 2, 1)
    checkBounds "solid angle", sdSolidAngle(p3(0, 0, 0), v2(0.5, 0.866), 2)
    checkBounds "cut sphere", sdCutSphere(p3(0, 0, 0), 1, -0.5)
    checkBounds "cut hollow sphere", sdCutHollowSphere(p3(0, 0, 0), 1, -0.5, 0.1)
    checkBounds "cut hollow sphere, cut above the center", sdCutHollowSphere(p3(0, 0, 0), 1, 0.5, 0.1)
    checkBounds "death star", sdDeathStar(p3(0, 0, 0), 1, 0.6, 0.8)
    checkBounds "round cone", sdRoundCone(p3(0, 0, 0), 0.5, 0.3, 1.5)
    checkBounds "round cone between points", sdRoundCone(p3(0, 0, 0), p3(0, 2, 0), 0.5, 0.3)
    checkBounds "vesica segment", sdVesicaSegment(p3(0, 0, 0), p3(0, 3, 0), 1)
    checkBounds "rhombus", sdRhombus(p3(0, 0, 0), 1, 0.7, 0.5, 0.2)
    checkBounds "rhombus without rounding", sdRhombus(p3(0, 0, 0), 1, 0.7, 0.5, 0)
    checkBounds "octahedron", sdOctahedron(p3(0, 0, 0), 1)
    checkBounds "octahedron bound", sdOctahedronBound(p3(0, 0, 0), 1)
    checkBounds "pyramid", sdPyramid(p3(0, 0, 0), 1)
    checkBounds "ellipsoid", sdEllipsoid(p3(0, 0, 0), v3(1, 0.6, 0.75))
    checkBounds "tri prism", sdTriPrism(p3(0, 0, 0), 1, 0.5)
    checkBounds "triangle", udTriangle(p3(0, 0, 0), p3(4, 0, 0), p3(0, 0, 4))
    checkBounds "quad", udQuad(p3(0, 0, 0), p3(4, 0, 0), p3(4, 0, 3), p3(0, 0, 3))
    checkBounds "extruded circle", sdCircle(p2(0, 0), 1).opExtrusion(0.5)
    checkBounds "revolved circle", sdCircle(p2(1, 0), 0.5).opRevolution(0)
    checkBounds "union", sdSphere(p3(0, 0, 0), 1).opUnion(sdBox(p3(1.5, 0, 0), v3(1, 0.5, 0.5)))
    checkBounds "subtraction", sdSphere(p3(0, 0, 0), 1).opSubtraction(sdBox(p3(1.5, 0, 0), v3(1, 0.5, 0.5)))
    checkBounds "intersection", sdSphere(p3(0, 0, 0), 1).opIntersection(sdBox(p3(1.5, 0, 0), v3(1, 0.5, 0.5))), exact = false
    checkBounds "xor", sdSphere(p3(0, 0, 0), 1).opXor(sdBox(p3(1.5, 0, 0), v3(1, 0.5, 0.5)))
    checkBounds "smooth union", sdSphere(p3(0, 0, 0), 1).opSmoothUnion(sdSphere(p3(1.5, 0, 0), 1), 0.5)
    checkBounds "smooth subtraction", sdSphere(p3(0, 0, 0), 1).opSmoothSubtraction(sdSphere(p3(1.5, 0, 0), 1), 0.5)
    checkBounds "smooth intersection", sdSphere(p3(0, 0, 0), 1).opSmoothIntersection(sdBox(p3(0, 0, 0), v3(0.75, 0.55, 0.75)), 0.25), exact = false
    checkBounds "round", sdSphere(p3(0, 0, 0), 1).opRound(0.3)
    checkBounds "negative round", sdSphere(p3(0, 0, 0), 1).opRound(-0.3)
    checkBounds "onion", sdBox(p3(0, 1, 0), v3(0.75, 0.75, 0.75)).opOnion(0.22)
    checkBounds "translate", sdBox(p3(0, 0, 0), v3(1, 2, 3)).opTranslate(v3(5, 0, -2))
    checkBounds "rotate", sdBox(p3(0, 0, 0), v3(1, 0.6, 1.4)).opRotate(p3(0, 0, 0), v3(0.3, 0.5, 0.8).normal, 0.7)
    checkBounds "scale", sdBox(p3(0, 0, 0), v3(1, 2, 3)).opScale(2)
    checkBounds "sym", sdBox(p3(3, 0, 0), v3(1, 1, 1)).opSymX
    checkBounds "sym of a shape crossing the plane", sdBox(p3(0.5, 0, 0), v3(1, 1, 1)).opSymX
    checkBounds "elongate", sdSphere(p3(0, 0, 0), 1).opElongate(v3(0, 2, 0))
    checkBounds "exact elongate", sdSphere(p3(0, 0, 0), 1).opElongateExact(v3(0, 2, 0))
    checkBounds "limited repetition", sdSphere(p3(0, 0, 0), 0.5).opLimitedRepetition(v3(2, 0, 2), v3(2, 0, 1))
    checkBounds "transform", sdBox(p3(0, 0, 0), v3(1, 2, 3)).opTransform(placement(v3(0.2, 1, 0.4).normal, p3(1, 2, 3)))

  test "2D primitives":
    template cb(name: string, s: Sdf2, exact = true) = checkBounds name, s, exact
    cb "circle", sdCircle(p2(1, 2), 2)
    cb "box", sdBox(p2(0, 0), v2(1, 2))
    cb "rounded box", sdRoundedBox(p2(0, 0), v2(1, 2), 0.5)
    cb "rounded box corners", sdRoundedBox(p2(0, 0), v2(1, 1), 0.4, 0, 0, 0)
    cb "chamfer box", sdChamferBox(p2(0, 0), v2(1, 1), 0.5)
    cb "oriented box", sdOrientedBox(p2(-2, 0), p2(2, 1), 1)
    cb "segment", sdSegment(p2(0, 0), p2(2, 1))
    cb "capsule", sdCapsule(p2(0, 0), p2(2, 1), 0.5)
    cb "uneven capsule", sdUnevenCapsule(p2(0, -0.8), 0.75, 0.4, 1.6)
    cb "rhombus", sdRhombus(p2(0, 0), v2(1, 0.65))
    cb "trapezoid", sdTrapezoid(p2(0, 0), 1, 0.5, 0.75)
    cb "parallelogram", sdParallelogram(p2(0, 0), 0.75, 0.55, 0.45)
    cb "equilateral triangle", sdEquilateralTriangle(p2(0, 0), 1)
    cb "isosceles triangle", sdTriangleIsosceles(p2(0, 0), 2, 4)
    cb "triangle", sdTriangle(p2(0, 0.8), p2(-1, -0.6), p2(1, -0.6))
    cb "polygon", sdPolygon([p2(-1, -1), p2(1, -1), p2(1, 1), p2(-1, 1)])
    cb "polyline", sdPolyline([p2(0, 0), p2(2, 0), p2(2, 2)])
    cb "bezier", sdBezier(p2(0, 0), p2(1, 2), p2(2, 0))
    cb "pentagon", sdPentagon(p2(0, 0), 1)
    cb "hexagon", sdHexagon(p2(0, 0), 1)
    cb "octogon", sdOctogon(p2(0, 0), 1)
    cb "hexagram", sdHexagram(p2(0, 0), 1)
    cb "pentagram", sdPentagram(p2(0, 0), 1)
    cb "star", sdStar(p2(0, 0), 1, 5, 2.5)
    cb "pie", sdPie(p2(0, 0), v2(0.5, 0.866), 2)
    cb "cut disk", sdCutDisk(p2(0, 0), 1, -0.5)
    cb "arc", sdArc(p2(0, 0), v2(1, 0), 2, 0.5)
    cb "ring", sdRing(p2(0, 0), v2(0, -1).NormalVec2, 2, 1)
    cb "horseshoe", sdHorseshoe(p2(0, 0), v2(0.5, 0.866), 1, 0.3, 0.2)
    cb "vesica", sdVesica(p2(0, 0), 1, 0.45)
    cb "oriented vesica", sdOrientedVesica(p2(0, 0), p2(0, 3), 1)
    cb "moon", sdMoon(p2(0, 0), 0.7, 1, 0.6)
    cb "rounded cross", sdRoundedCross(p2(0, 0), 0.5)
    cb "cross", sdCross(p2(0, 0), 0.3, 1, 0.1)
    cb "rounded x", sdRoundedX(p2(0, 0), 1, 0.2)
    cb "egg", sdEgg(p2(0, 0), 2, 1, 0.7, 0.8)
    cb "heart", sdHeart(p2(0, -0.5))
    cb "ellipse", sdEllipse(p2(0, 0), v2(2, 1))
    cb "union", sdCircle(p2(0, 0), 1).opUnion(sdBox(p2(1.5, 0), v2(1, 0.5)))
    cb "subtraction", sdCircle(p2(0, 0), 1).opSubtraction(sdBox(p2(1.5, 0), v2(1, 0.5)))
    cb "intersection", sdCircle(p2(0, 0), 1).opIntersection(sdBox(p2(0, 0), v2(0.75, 0.55))), exact = false
    cb "xor", sdCircle(p2(0, 0), 1).opXor(sdBox(p2(1.5, 0), v2(1, 0.5)))
    cb "smooth union", sdCircle(p2(0, 0), 1).opSmoothUnion(sdCircle(p2(1.5, 0), 1), 0.5)
    cb "smooth subtraction", sdCircle(p2(0, 0), 1).opSmoothSubtraction(sdCircle(p2(1.5, 0), 1), 0.5)
    cb "smooth intersection", sdCircle(p2(0, 0), 1).opSmoothIntersection(sdBox(p2(0, 0), v2(0.75, 0.55)), 0.25), exact = false
    cb "round", sdBox(p2(0, 0), v2(1, 1)).opRound(0.5)
    cb "negative round", sdBox(p2(0, 0), v2(1, 1)).opRound(-0.5)
    cb "onion", sdCircle(p2(0, 0), 1).opOnion(0.4)
    cb "translate", sdBox(p2(0, 0), v2(1, 2)).opTranslate(v2(5, -2))
    cb "rotate", sdBox(p2(0, 0), v2(1, 1)).opRotate(p2(0, 0), Pi/4)
    cb "scale", sdCircle(p2(0, 0), 1).opScale(3)
    cb "sym", sdBox(p2(3, 0), v2(1, 1)).opSymX
    cb "sym of a shape crossing the axis", sdBox(p2(0.5, 0), v2(1, 1)).opSymX
    cb "elongate", sdCircle(p2(0, 0), 1).opElongate(v2(0, 2))
    cb "limited repetition", sdCircle(p2(0, 0), 0.5).opLimitedRepetition(v2(2, 0), v2(2, 0))

  test "bounds of the fixed primitives":
    # the side arcs of the egg bulge out of the two circles
    let
      egg = sdEgg(p2(0, 0), 2, 1, 0.7, 0.8)
      r = 0.5*(2 + 1 + 0.7) / 0.8  # radius of the side arcs
      da = r - 1
      db = r - 0.7
      yy = (db*db - da*da - 4) / 4
      xx = sqrt(da*da - yy*yy)
    check close(egg.dist(p2(r - xx, -yy)), 0)  # the widest point of the side arc
    check close(egg.bounds2.max.x, r - xx)
    check egg.bounds2.min.y == -1 and close(egg.bounds2.max.y, 2.7)
    # the hollow cut sphere keeps the dome like `sdCutSphere` does
    let
      dome = sdCutHollowSphere(p3(0, 0, 0), 1, 0.5, 0.1)
      w = sqrt(0.75)
    check close(dome.dist(p3(0, 0.9, 0)), 0)
    check close(dome.dist(p3(0, 1.1, 0)), 0)
    check dome.dist(p3(0, -0.9, 0)) > 1
    check dome.dist(p3(w, 0.45, 0)) < 0  # the rim goes below the cut plane
    check close(dome.bounds3.min.y, 0.4)
    # the rounded rhombus is exact beyond its vertices too
    let rhombus = sdRhombus(p3(0, 0, 0), 1, 0.7, 0.5, 0.2)
    check close(rhombus.dist(p3(2, 0, 0)), 0.8)
    check close(rhombus.dist(p3(0, 0, 2)), 1.1)
    check close(rhombus.bounds3.max.x, 1.2)
    check close(rhombus.bounds3.max.z, 0.9)


suite "sdf optimize: polygonization":
  test "gasket":
    var outerPts: seq[Point2] = @[]
    for i in 0..<8:
      let a = Pi/8 + i.Float * Pi/4
      outerPts.add (v2(a.cos, a.sin) * 3.0).toPoint
    let gasket = sdPolygon(outerPts).opRound(0.2)
      .opSubtraction(sdCircle(p2(0, 0), 1.0))
      .opSubtraction(sdCircle(p2(2.0, 1.2), 0.3).opSymX.opSymY)
      .opExtrusion(0.4)
    let
      grid = gasket.polygonize(step = 0.06)
      optimizedGrid = gasket.optimized.polygonize(step = 0.06)
    check optimizedGrid.isWatertight
    check optimizedGrid.points.len == grid.points.len
    check (optimizedGrid.meshVolume - grid.meshVolume).abs < 1e-6 * grid.meshVolume.abs

  test "scene of many shapes":
    let stem = sdRoundCone(p3(0, 0.1, 0), 0.55, 0.75, 1.5)
    let cap = sdSphere(p3(0, 2, 0), 1.55)
      .opIntersection(sdPlane(p3(0, 1.45, 0), v3(0, -1, 0).NormalVec3))
    var scene = stem.opSmoothUnion(cap, 0.3).opRound(0.05)
    for i in 1..<12:
      scene = scene.opUnion(
        stem.opSmoothUnion(cap, 0.3).opRound(0.05).opTranslate(v3(i.Float * 1.3, 0, (i mod 3).Float)))
    let bounds = scene.bounds3
    let
      grid = scene.polygonize(bounds.expanded(0.2), step = 0.08)
      optimizedGrid = scene.optimized.polygonize(bounds.expanded(0.2), step = 0.08)
    check optimizedGrid.isWatertight
    check (optimizedGrid.meshVolume - grid.meshVolume).abs < 1e-6 * grid.meshVolume.abs

  test "twisted shape keeps needing explicit bounds":
    let twisted = sdBox(p3(0, 1, 0), v3(0.85, 0.3, 0.3)).opTwist(2.2).optimized
    expect ValueError:
      discard twisted.polygonize(step = 0.5)
    let grid = twisted.polygonize(bounds3(p3(-1.6, 0, -1.6), p3(1.6, 2, 1.6)), step = 0.1)
    check grid.isWatertight
