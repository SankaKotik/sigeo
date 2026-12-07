## Visual test: constraint solver (sigeo/solver/equations) on sketch-like problems.
## Faint grey = starting guesses of the unknowns, bright = solved geometry, red = not solved.
## [Space] — randomize the starting guesses and solve again.
##
## Cells: [top-left] belt around two pulleys (two tangent lines, 8 unknowns),
##        [top-right] circle through 3 points (center and radius unknown),
##        [bottom-left] fillet between two lines (center and both tangent points unknown),
##        [bottom-right] triangle with two given sides and its inscribed circle.

import std/[math, random]
import pkg/[chroma, siwin, vmath]
import rice
import sigeo/[core, solver]
import ./drawutils

type
  Problem = object
    values: seq[Float]
      ## unknowns, changed in place by the solver
    home: seq[Float]
      ## default starting guesses
    start: seq[Float]
      ## guesses of the last solve, drawn faint
    spread: Float
    equations: seq[Expression]
    unknowns: seq[ptr Float]
    color: Color
    draw: proc(ctx: DrawContext, v: seq[Float], color: Color, thickness: Float)
    solved: bool


const
  cellW = 640
  cellH = 400

  pulleyA = v2(170, 230)
  pulleyAR = 75'f64
  pulleyB = v2(470, 230)
  pulleyBR = 45'f64

  knotPoints = [v2(780, 270), v2(900, 120), v2(1050, 240)]

  filletR = 110'f64
  filletLineA = (v2(60, 740), v2(1, 0))
  filletLineB = (v2(400, 450), v2(0, 1))

  triangleA = p2(790, 780)
  triangleB = p2(1090, 780)
  triangleSide = 380'f64

  guessColor = color(0.45, 0.45, 0.45)
  failColor = color(1.0, 0.25, 0.25)
  fixedColor = color(0.72, 0.72, 0.72)

let app = newVisualTest(
  title = "sigeo solver — [Space] re-generate starting guesses (grey = initial, bright = solved)",
  size = ivec2(cellW * 2, cellH * 2),
  contentCenter = vec2(cellW, cellH),
)


# expressions of 2d vectors

type VecE = array[2, Expression]

proc lit(x, y: Float): VecE = [lit(x), lit(y)]
proc term(x, y: ptr Float): VecE = [term(x), term(y)]
proc `-`(a, b: VecE): VecE = [a[0] - b[0], a[1] - b[1]]
proc dot(a, b: VecE): Expression = a[0] * b[0] + a[1] * b[1]
proc cross(a, b: VecE): Expression = a[0] * b[1] - a[1] * b[0]
proc len2(a: VecE): Expression = a[0].sqr + a[1].sqr
proc lit(v: V2): VecE = lit(v.x, v.y)
proc lit(v: P2): VecE = lit(v.x, v.y)


# drawing

proc drawCircle(ctx: DrawContext, c: V2, r: Float, color: Color, thickness = 1.5) =
  var pts: seq[Point2]
  for i in 0..96:
    let t = Float(i) * (2 * Pi / Float(96))
    pts.add point2(c.x + r * cos(t), c.y + r * sin(t))
  ctx.drawPolyline(pts, color, thickness)

proc drawArc(ctx: DrawContext, c, a, b: V2, color: Color, thickness = 1.5) =
  ## shortest arc from `a` to `b` around `c`
  let
    a0 = arctan2(a.y - c.y, a.x - c.x)
    r = (a - c).length
  var d = arctan2(b.y - c.y, b.x - c.x) - a0
  while d > Pi: d -= 2 * Pi
  while d < -Pi: d += 2 * Pi
  var pts: seq[Point2]
  for i in 0..48:
    let t = a0 + d * (Float(i) / 48)
    pts.add point2(c.x + r * cos(t), c.y + r * sin(t))
  ctx.drawPolyline(pts, color, thickness)


# problems

var problems: seq[Problem]

proc addProblem(
  home: seq[Float],
  spread: Float,
  color: Color,
  equations: proc(unknowns: seq[ptr Float]): seq[Expression],
  draw: proc(ctx: DrawContext, v: seq[Float], color: Color, thickness: Float),
) =
  var p = Problem(values: home, home: home, start: home, spread: spread, color: color, draw: draw)
  for t in p.values.mitems: p.unknowns.add t.addr
  p.equations = equations(p.unknowns)
  problems.add p

proc tangentLine(p, q, c: VecE, rPulley: Float): seq[Expression] =
  ## `p` lies on the pulley with center `c` and radius `rPulley`, the line `pq` is tangent to the pulley
  @[len2(p - c) - lit(rPulley * rPulley), dot(p - c, q - p)]

proc beltEquations(u: seq[ptr Float]): seq[Expression] =
  for i in [0, 4]:
    let
      p = term(u[i], u[i + 1])
      q = term(u[i + 2], u[i + 3])
    result.add tangentLine(p, q, lit(pulleyA), pulleyAR)
    result.add tangentLine(q, p, lit(pulleyB), pulleyBR)

proc beltDraw(ctx: DrawContext, v: seq[Float], color: Color, thickness: Float) =
  for i in [0, 4]:
    let
      p = point2(v[i], v[i + 1])
      q = point2(v[i + 2], v[i + 3])
    ctx.drawSegment(p, q, color, thickness)
    ctx.drawDot(p, color, thickness + 2)
    ctx.drawDot(q, color, thickness + 2)

proc knotEquations(u: seq[ptr Float]): seq[Expression] =
  let
    c = term(u[0], u[1])
    r = term(u[2])
  for p in knotPoints: result.add len2(c - lit(p)) - r.sqr

proc knotDraw(ctx: DrawContext, v: seq[Float], color: Color, thickness: Float) =
  ctx.drawCircle(v2(v[0], v[1]), v[2], color, thickness)
  ctx.drawDot(point2(v[0], v[1]), color, thickness + 2)

proc filletEquations(u: seq[ptr Float]): seq[Expression] =
  let
    c = term(u[0], u[1])
    t1 = term(u[2], u[3])
    t2 = term(u[4], u[5])
    (a1, d1) = filletLineA
    (a2, d2) = filletLineB
  result = @[
    cross(t1 - lit(a1), lit(d1)),
    cross(t2 - lit(a2), lit(d2)),
    dot(c - t1, lit(d1)),
    dot(c - t2, lit(d2)),
    len2(c - t1) - lit(filletR * filletR),
    len2(c - t2) - lit(filletR * filletR),
  ]

proc filletDraw(ctx: DrawContext, v: seq[Float], color: Color, thickness: Float) =
  let
    t1 = v2(v[2], v[3])
    t2 = v2(v[4], v[5])
  ctx.drawSegment(filletLineA[0].P2, t1.P2, color, thickness)
  ctx.drawSegment(filletLineB[0].P2, t2.P2, color, thickness)
  ctx.drawArc(v2(v[0], v[1]), t1, t2, color, thickness)
  ctx.drawDot(p2(v[0], v[1]), color, thickness + 1)

proc triangleEquations(u: seq[ptr Float]): seq[Expression] =
  let
    a = lit(triangleA)
    b = lit(triangleB)
    p = term(u[0], u[1])
    c = term(u[2], u[3])
    r = term(u[4])
  result = @[
    len2(p - a) - lit(triangleSide * triangleSide),
    len2(p - b) - lit(triangleSide * triangleSide),
    cross(c - a, b - a).sqr - r.sqr * len2(b - a),
    cross(c - a, p - a).sqr - r.sqr * len2(p - a),
    cross(c - b, p - b).sqr - r.sqr * len2(p - b),
  ]

proc triangleDraw(ctx: DrawContext, v: seq[Float], color: Color, thickness: Float) =
  let p = point2(v[0], v[1])
  ctx.drawSegment(triangleA, p, color, thickness)
  ctx.drawSegment(triangleB, p, color, thickness)
  ctx.drawCircle(v2(v[2], v[3]), v[4], color, thickness)
  ctx.drawDot(p, color, thickness + 2)

addProblem(
  @[pulleyA.x, pulleyA.y - pulleyAR, pulleyB.x, pulleyB.y - pulleyBR, pulleyA.x, pulleyA.y + pulleyAR, pulleyB.x, pulleyB.y + pulleyBR],
  70,
  color(1.0, 0.72, 0.2),
  beltEquations,
  beltDraw,
)
addProblem(@[930'f64, 200, 30], 80, color(0.35, 0.75, 1.0), knotEquations, knotDraw)
addProblem(@[320'f64, 660, 200, 735, 395, 520], 70, color(0.5, 0.9, 0.55), filletEquations, filletDraw)
addProblem(@[900'f64, 500, 940, 650, 40], 70, color(0.95, 0.5, 0.8), triangleEquations, triangleDraw)


proc solve() =
  for p in problems.mitems:
    p.start = p.values
    p.solved = EquationSystem(equations: p.equations, unknowns: p.unknowns).solve()

proc randomizeGuesses() =
  for p in problems.mitems:
    for i in 0..<p.values.len: p.values[i] = p.home[i] + rand(-p.spread..p.spread)
  solve()

proc draw(ctx: DrawContext) =
  ctx.drawSegment(point2(cellW, 0), point2(cellW, cellH * 2), color(0.25, 0.25, 0.25), 1)
  ctx.drawSegment(point2(0, cellH), point2(cellW * 2, cellH), color(0.25, 0.25, 0.25), 1)

  ctx.drawCircle(pulleyA, pulleyAR, fixedColor, 2)
  ctx.drawCircle(pulleyB, pulleyBR, fixedColor, 2)
  for p in knotPoints: ctx.drawDot(p.P2, fixedColor, 5)
  ctx.drawSegment(filletLineA[0].P2, filletLineB[0].P2, color(0.32, 0.32, 0.32), 1)
  ctx.drawSegment(filletLineB[0].P2, point2(400, 780), color(0.32, 0.32, 0.32), 1)
  ctx.drawSegment(triangleA, triangleB, fixedColor, 2)

  for p in problems:
    p.draw(ctx, p.start, guessColor, 1)
    p.draw(ctx, p.values, (if p.solved: p.color else: failColor), 2.5)


app.onKey proc(e: KeyEvent) =
  if e.pressed and e.key == Key.space:
    randomizeGuesses()
    redraw e.window

app.onAutoRun proc(ctx: DrawContext) =
  draw ctx
  app.saveScreenshot "solved"
  for i in 1..3:
    app.keyTap Key.space
    app.saveScreenshot "random" & $i

randomize 7
solve()
app.run proc(ctx: DrawContext) = draw ctx
