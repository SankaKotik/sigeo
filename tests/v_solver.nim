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
    values: seq[float32]
      ## unknowns, changed in place by the solver
    home: seq[float32]
      ## default starting guesses
    start: seq[float32]
      ## guesses of the last solve, drawn faint
    spread: float32
    equations: seq[Expression]
    unknowns: seq[ptr float32]
    color: Color
    draw: proc(ctx: DrawContext, v: seq[float32], color: Color, thickness: float32)
    solved: bool


const
  cellW = 640
  cellH = 400

  pulleyA = vec2(170, 230)
  pulleyAR = 75'f32
  pulleyB = vec2(470, 230)
  pulleyBR = 45'f32

  knotPoints = [vec2(780, 270), vec2(900, 120), vec2(1050, 240)]

  filletR = 110'f32
  filletLineA = (vec2(60, 740), vec2(1, 0))
  filletLineB = (vec2(400, 450), vec2(0, 1))

  triangleA = vec2(790, 780)
  triangleB = vec2(1090, 780)
  triangleSide = 380'f32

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

proc lit(x, y: float32): VecE = [lit(x), lit(y)]
proc term(x, y: ptr float32): VecE = [term(x), term(y)]
proc `-`(a, b: VecE): VecE = [a[0] - b[0], a[1] - b[1]]
proc dot(a, b: VecE): Expression = a[0] * b[0] + a[1] * b[1]
proc cross(a, b: VecE): Expression = a[0] * b[1] - a[1] * b[0]
proc len2(a: VecE): Expression = a[0].sqr + a[1].sqr
proc lit(v: Vec2): VecE = lit(v.x, v.y)
proc point(v: Vec2): Point2 = point2(v.x, v.y)


# drawing

proc drawCircle(ctx: DrawContext, c: Vec2, r: float32, color: Color, thickness = 1.5) =
  var pts: seq[Point2]
  for i in 0..96:
    let t = i.float32 * (2 * Pi / 96).float32
    pts.add point2(c.x + r * cos(t), c.y + r * sin(t))
  ctx.drawPolyline(pts, color, thickness)

proc drawArc(ctx: DrawContext, c, a, b: Vec2, color: Color, thickness = 1.5) =
  ## shortest arc from `a` to `b` around `c`
  let
    a0 = arctan2(a.y - c.y, a.x - c.x)
    r = (a - c).length
  var d = arctan2(b.y - c.y, b.x - c.x) - a0
  while d > Pi: d -= 2 * Pi
  while d < -Pi: d += 2 * Pi
  var pts: seq[Point2]
  for i in 0..48:
    let t = a0 + d * (i.float32 / 48)
    pts.add point2(c.x + r * cos(t), c.y + r * sin(t))
  ctx.drawPolyline(pts, color, thickness)


# problems

var problems: seq[Problem]

proc addProblem(
  home: seq[float32],
  spread: float32,
  color: Color,
  equations: proc(unknowns: seq[ptr float32]): seq[Expression],
  draw: proc(ctx: DrawContext, v: seq[float32], color: Color, thickness: float32),
) =
  var p = Problem(values: home, home: home, start: home, spread: spread, color: color, draw: draw)
  for t in p.values.mitems: p.unknowns.add t.addr
  p.equations = equations(p.unknowns)
  problems.add p

proc tangentLine(p, q, c: VecE, rPulley: float32): seq[Expression] =
  ## `p` lies on the pulley with center `c` and radius `rPulley`, the line `pq` is tangent to the pulley
  @[len2(p - c) - lit(rPulley * rPulley), dot(p - c, q - p)]

proc beltEquations(u: seq[ptr float32]): seq[Expression] =
  for i in [0, 4]:
    let
      p = term(u[i], u[i + 1])
      q = term(u[i + 2], u[i + 3])
    result.add tangentLine(p, q, lit(pulleyA), pulleyAR)
    result.add tangentLine(q, p, lit(pulleyB), pulleyBR)

proc beltDraw(ctx: DrawContext, v: seq[float32], color: Color, thickness: float32) =
  for i in [0, 4]:
    let
      p = point2(v[i], v[i + 1])
      q = point2(v[i + 2], v[i + 3])
    ctx.drawSegment(p, q, color, thickness)
    ctx.drawDot(p, color, thickness + 2)
    ctx.drawDot(q, color, thickness + 2)

proc knotEquations(u: seq[ptr float32]): seq[Expression] =
  let
    c = term(u[0], u[1])
    r = term(u[2])
  for p in knotPoints: result.add len2(c - lit(p)) - r.sqr

proc knotDraw(ctx: DrawContext, v: seq[float32], color: Color, thickness: float32) =
  ctx.drawCircle(vec2(v[0], v[1]), v[2], color, thickness)
  ctx.drawDot(point2(v[0], v[1]), color, thickness + 2)

proc filletEquations(u: seq[ptr float32]): seq[Expression] =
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

proc filletDraw(ctx: DrawContext, v: seq[float32], color: Color, thickness: float32) =
  let
    t1 = vec2(v[2], v[3])
    t2 = vec2(v[4], v[5])
  ctx.drawSegment(point(filletLineA[0]), point(t1), color, thickness)
  ctx.drawSegment(point(filletLineB[0]), point(t2), color, thickness)
  ctx.drawArc(vec2(v[0], v[1]), t1, t2, color, thickness)
  ctx.drawDot(point(vec2(v[0], v[1])), color, thickness + 1)

proc triangleEquations(u: seq[ptr float32]): seq[Expression] =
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

proc triangleDraw(ctx: DrawContext, v: seq[float32], color: Color, thickness: float32) =
  let p = point2(v[0], v[1])
  ctx.drawSegment(point(triangleA), p, color, thickness)
  ctx.drawSegment(point(triangleB), p, color, thickness)
  ctx.drawCircle(vec2(v[2], v[3]), v[4], color, thickness)
  ctx.drawDot(p, color, thickness + 2)

addProblem(
  @[pulleyA.x, pulleyA.y - pulleyAR, pulleyB.x, pulleyB.y - pulleyBR, pulleyA.x, pulleyA.y + pulleyAR, pulleyB.x, pulleyB.y + pulleyBR],
  70,
  color(1.0, 0.72, 0.2),
  beltEquations,
  beltDraw,
)
addProblem(@[930'f32, 200, 30], 80, color(0.35, 0.75, 1.0), knotEquations, knotDraw)
addProblem(@[320'f32, 660, 200, 735, 395, 520], 70, color(0.5, 0.9, 0.55), filletEquations, filletDraw)
addProblem(@[900'f32, 500, 940, 650, 40], 70, color(0.95, 0.5, 0.8), triangleEquations, triangleDraw)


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
  for p in knotPoints: ctx.drawDot(point(p), fixedColor, 5)
  ctx.drawSegment(point(filletLineA[0]), point(filletLineB[0]), color(0.32, 0.32, 0.32), 1)
  ctx.drawSegment(point(filletLineB[0]), point2(400, 780), color(0.32, 0.32, 0.32), 1)
  ctx.drawSegment(point(triangleA), point(triangleB), fixedColor, 2)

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
