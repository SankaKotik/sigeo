## Sketch of 2d geometry (points, lines, circles, arcs) with constraints between them, solvable by sigeo/solver.
## see tests/v_solver_interactive.nim for an example of adding them interactively.
## todo: include this functionality into sigeo/solver, after polishing

import sigeo/[core, solver]

type
  SketchPoint* = ref object
    x*, y*: Float
    fixed*: bool
    held*: bool
      ## point is dragged by the mouse right now;
      ## treated as a constant while solving, so the rest of the sketch follows it

  CurveKind* = enum
    ckLine
    ckCircle
    ckArc
      ## part of a circle between the ends `p1` and `p2`, going in the positive angle direction
    ckEllipseArc
      ## part of an axis-aligned ellipse between angles `a0` and `a1`

  SketchCurve* = ref object
    kind*: CurveKind
    a*, b*: SketchPoint
      ## ends of a line
    center*: SketchPoint
      ## center of a circle or an arc
    p1*, p2*: SketchPoint
      ## ends of an arc; its radius is the distance from the center to them
    radius*: Float
      ## radius of a circle
    radiusFixed*: bool
      ## radius of a circle is a constant
    radiusHeld*: bool
      ## radius is dragged by the mouse right now, constant while solving
    rx*, ry*, a0*, a1*: Float
      ## half axes and angles of an ellipse arc

  ConstraintKind* = enum
    ckCoincident
      ## p1 and p2 are the same point
    ckPointOnCurve
      ## p1 lies on `curve`
    ckCurveTangent
      ## `curve` (a line) is tangent to `circle` (a circle)
    ckDistance
      ## distance between p1 and p2 equals `value`

  Constraint* = ref object
    kind*: ConstraintKind
    p1*, p2*: SketchPoint
    curve*: SketchCurve
    circle*: SketchCurve
    value*: Float

  Sketch* = ref object
    points*: seq[SketchPoint]
    curves*: seq[SketchCurve]
    constraints*: seq[Constraint]

  VecE = array[2, Expression]


# constants

const
  eps* = 1e-9


# functions

proc newSketch*(): Sketch =
  new result


proc addPoint*(sketch: Sketch, x, y: Float): SketchPoint =
  result = SketchPoint(x: x, y: y)
  sketch.points.add result


proc addLine*(sketch: Sketch, a, b: SketchPoint): SketchCurve =
  result = SketchCurve(kind: ckLine, a: a, b: b)
  sketch.curves.add result


proc addCircle*(sketch: Sketch, center: SketchPoint, radius: Float): SketchCurve =
  result = SketchCurve(kind: ckCircle, center: center, radius: radius)
  sketch.curves.add result


proc addArc*(sketch: Sketch, center, p1, p2: SketchPoint): SketchCurve =
  result = SketchCurve(kind: ckArc, center: center, p1: p1, p2: p2)
  sketch.curves.add result


proc addEllipseArc*(sketch: Sketch, center: SketchPoint, rx, ry, a0, a1: Float): SketchCurve =
  result = SketchCurve(kind: ckEllipseArc, center: center, rx: rx, ry: ry, a0: a0, a1: a1)
  sketch.curves.add result


proc addCoincident*(sketch: Sketch, p, q: SketchPoint) =
  sketch.constraints.add Constraint(kind: ckCoincident, p1: p, p2: q)


proc addPointOnCurve*(sketch: Sketch, p: SketchPoint, curve: SketchCurve) =
  assert curve.kind != ckEllipseArc
  sketch.constraints.add Constraint(kind: ckPointOnCurve, p1: p, curve: curve)


proc addTangent*(sketch: Sketch, line, circle: SketchCurve) =
  sketch.constraints.add Constraint(kind: ckCurveTangent, curve: line, circle: circle)


proc addDistance*(sketch: Sketch, p, q: SketchPoint, value: Float) =
  sketch.constraints.add Constraint(kind: ckDistance, p1: p, p2: q, value: value)


proc isCircle*(curve: SketchCurve): bool =
  ## a circle or an arc; both hold a center, an arc's radius comes from its ends
  curve.kind in {ckCircle, ckArc}


proc setFixed*(curve: SketchCurve, fixed = true) =
  ## fixes or frees all control points of the curve (the radius of a circle too)
  case curve.kind
  of ckLine:
    curve.a.fixed = fixed
    curve.b.fixed = fixed
  of ckCircle:
    curve.center.fixed = fixed
    curve.radiusFixed = fixed
  of ckArc:
    curve.center.fixed = fixed
    curve.p1.fixed = fixed
    curve.p2.fixed = fixed
  of ckEllipseArc:
    curve.center.fixed = fixed


proc isFixed*(curve: SketchCurve): bool =
  case curve.kind
  of ckLine: curve.a.fixed and curve.b.fixed
  of ckCircle: curve.center.fixed and curve.radiusFixed
  of ckArc: curve.center.fixed and curve.p1.fixed and curve.p2.fixed
  of ckEllipseArc: curve.center.fixed


# expressions of 2d points

proc `-`*(a, b: VecE): VecE = [a[0] - b[0], a[1] - b[1]]
proc dot*(a, b: VecE): Expression = a[0] * b[0] + a[1] * b[1]
proc cross*(a, b: VecE): Expression = a[0] * b[1] - a[1] * b[0]
proc len2*(a: VecE): Expression = a[0].sqr + a[1].sqr

proc vecTerm(p: SketchPoint): VecE = [term(p.x.addr), term(p.y.addr)]
proc radiusSqTerm(c: SketchCurve): Expression =
  ## squared radius: the radius of a circle, or the squared distance from the
  ## center to an end of an arc
  case c.kind
  of ckCircle:
    term(c.radius.addr).sqr
  of ckArc:
    let
      p1 = vecTerm(c.p1)
      ctr = vecTerm(c.center)
    len2(p1 - ctr)
  else:
    raiseAssert "not a circle"


proc constraintEquations(c: Constraint): seq[Expression] =
  case c.kind
  of ckCoincident:
    let
      p = vecTerm(c.p1)
      q = vecTerm(c.p2)
    result = @[`a=b`[p[0], q[0]], `a=b`[p[1], q[1]]]

  of ckPointOnCurve:
    let p = vecTerm(c.p1)
    case c.curve.kind
    of ckLine:
      let
        a = vecTerm(c.curve.a)
        b = vecTerm(c.curve.b)
      # p lies on the line through a and b: (p - a) is parallel to (b - a)
      result = @[cross(p - a, b - a)]
    of ckCircle, ckArc:
      # p lies on the circle: |p - center| = radius
      let ctr = vecTerm(c.curve.center)
      result = @[len2(p - ctr) - radiusSqTerm(c.curve)]
    of ckEllipseArc:
      discard # addPointOnCurve asserts against ellipse arcs

  of ckCurveTangent:
    assert c.curve.kind == ckLine and c.circle.isCircle
    let
      a = vecTerm(c.curve.a)
      b = vecTerm(c.curve.b)
      ctr = vecTerm(c.circle.center)
      rSq = radiusSqTerm(c.circle)
    # distance from the center to the line through a and b equals the radius, squared
    result = @[cross(ctr - a, b - a).sqr - rSq * len2(b - a)]

  of ckDistance:
    let
      p = vecTerm(c.p1)
      q = vecTerm(c.p2)
    result = @[len2(p - q) - lit(c.value * c.value)]


proc sketchEquations*(sketch: Sketch): seq[Expression] =
  for c in sketch.constraints:
    result.add c.constraintEquations()
  for c in sketch.curves:
    if c.kind == ckArc:
      # both ends of an arc lie on one circle around the center
      let
        p1 = vecTerm(c.p1)
        p2 = vecTerm(c.p2)
        ctr = vecTerm(c.center)
      result.add len2(p1 - ctr) - len2(p2 - ctr)


proc sketchUnknowns*(sketch: Sketch): seq[ptr Float] =
  for p in sketch.points:
    if not p.fixed and not p.held:
      result.add p.x.addr
      result.add p.y.addr
  for c in sketch.curves:
    if c.kind == ckCircle and not c.radiusFixed and not c.radiusHeld:
      result.add c.radius.addr


proc snapshot*(sketch: Sketch): seq[Float] =
  ## values of all the parameters, to restore the system before a drag
  for p in sketch.points:
    result.add p.x
    result.add p.y
  for c in sketch.curves:
    if c.kind == ckCircle:
      result.add c.radius


proc restore*(sketch: Sketch, s: seq[Float]) =
  var i = 0
  for p in sketch.points:
    p.x = s[i]
    p.y = s[i + 1]
    inc i, 2
  for c in sketch.curves:
    if c.kind == ckCircle:
      c.radius = s[i]
      inc i


proc solve*(sketch: Sketch): bool =
  EquationSystem(equations: sketchEquations(sketch), unknowns: sketchUnknowns(sketch)).solve()


when isMainModule:
  # a point that lies both on a fixed line and on a fixed circle
  let sketch = newSketch()

  let
    a = sketch.addPoint(0, 0)
    b = sketch.addPoint(200, 100)
  setFixed(sketch.addLine(a, b))
  setFixed(sketch.addCircle(sketch.addPoint(100, 0), 80))

  let p = sketch.addPoint(150, 40)
  addPointOnCurve(sketch, p, sketch.curves[0])
  addPointOnCurve(sketch, p, sketch.curves[1])

  echo "solved: ", sketch.solve()
  echo "p = (", p.x, ", ", p.y, ")"