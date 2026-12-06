import std/[math, random, unittest]
import sigeo/solver/[expressions, equations]


proc sys(equations: openArray[Expression], unknowns: openArray[ptr float32]): bool =
  EquationSystem(equations: @equations, unknowns: @unknowns).solve()

proc near(a, b: float32, eps = 1e-5): bool =
  abs(a - b) <= eps * max(1'f32, abs(b))

proc len2(x, y: Expression): Expression = x.sqr + y.sqr

proc tangentToLine(cx, cy, r, ax, ay, bx, by: Expression): Expression =
  ## the circle of radius `r` and center `(cx, cy)` is tangent to the line through points `a` and `b`
  let
    ux = bx - ax
    uy = by - ay
  ((cx - ax) * uy - (cy - ay) * ux).sqr - r.sqr * len2(ux, uy)

const threePoints = [(0'f32, 0'f32), (4'f32, 0'f32), (2'f32, 3'f32)]

proc circleThrough3Points(cx, cy, r: ptr float32): EquationSystem =
  ## circle with center `(cx, cy)` and radius `r`
  let
    Cx = term(cx)
    Cy = term(cy)
    R = term(r)
  result = EquationSystem(unknowns: @[cx, cy, r])
  for p in threePoints:
    result.equations.add len2(lit(p[0]) - Cx, lit(p[1]) - Cy) - R.sqr

proc tangentCircleSystem(px, py, cx, cy, r: ptr float32): EquationSystem =
  ## apex of the triangle and its inscribed circle, the base and the length of the sides are fixed
  let
    X = term(px)
    Y = term(py)
    Cx = term(cx)
    Cy = term(cy)
    R = term(r)
  EquationSystem(
    unknowns: @[px, py, cx, cy, r],
    equations: @[
      len2(X - lit(790), Y - lit(780)) - lit(380'f32 * 380),
      len2(X - lit(1090), Y - lit(780)) - lit(380'f32 * 380),
      tangentToLine(Cx, Cy, R, lit(790), lit(780), lit(1090), lit(780)),
      tangentToLine(Cx, Cy, R, lit(790), lit(780), X, Y),
      tangentToLine(Cx, Cy, R, lit(1090), lit(780), X, Y)])

proc isTangentCircle(px, py, cx, cy, r: float32): bool =
  ## checks the triangle of `tangentCircleSystem` by float64 distances, independently of the solver
  proc sideLength(ax, ay: float32): float64 = sqrt((float64(px) - ax) ^ 2 + (float64(py) - ay) ^ 2)
  proc distanceToLine(ax, ay, bx, by: float32): float64 =
    let
      ux = float64(bx) - ax
      uy = float64(by) - ay
    abs((float64(cx) - ax) * uy - (float64(cy) - ay) * ux) / sqrt(ux * ux + uy * uy)
  let radius = float64(abs(r))
  result = abs(sideLength(790, 780) - 380) < 1e-3 and abs(sideLength(1090, 780) - 380) < 1e-3
  for (ax, ay, bx, by) in [(790'f32, 780'f32, 1090'f32, 780'f32), (790'f32, 780'f32, px, py), (1090'f32, 780'f32, px, py)]:
    result = result and abs(distanceToLine(ax, ay, bx, by) - radius) < 1e-3 * radius

proc guess(base: float32): float32 =
  ## `base` plus a random offset within the spread of the starting guesses in sketches
  base + rand(-150'f32..150'f32)

proc circleLineX(cx, cy, r, x0, y0: float32, x, y: var float32): bool =
  x = x0
  y = y0
  let
    X = term(x.addr)
    Y = term(y.addr)
    onCircle = (X - lit(cx)).sqr + (Y - lit(cy)).sqr - lit(r).sqr
  sys([onCircle, X - Y], [x.addr, y.addr])


test "f(x) = 0 for one unknown":
  var x = 1'f32
  check solve(term(x.addr).sqr - lit(2), x.addr)
  check x == sqrt(2'f32)

  check solve(lit(1) / term(x.addr) - lit(4), x.addr)
  check x == 0.25'f32

  check solve(abs(term(x.addr)) - lit(3), x.addr)
  check x == 3'f32

test "relation a = b":
  var x = 1'f32
  check solve(`a=b`[term(x.addr).sqr, lit(2)], x.addr)
  check x == sqrt(2'f32)

test "sympy nsolve docs example":
  var
    x = -1'f32
    y = 1'f32
  let
    X = term(x.addr)
    Y = term(y.addr)
  check sys([lit(3) * X.sqr - lit(2) * Y.sqr - lit(1),
             X.sqr - lit(2) * X + Y.sqr + lit(2) * Y - lit(8)],
            [x.addr, y.addr])
  check near(x, -1.19287309935246'f32)
  check near(y, 1.27844411169911'f32)

test "mpmath findroot docs example":
  block:
    var
      x = 0'f32
      y = 0'f32
    let
      X = term(x.addr)
      Y = term(y.addr)
    check sys([X.sqr + Y, lit(5) * X.sqr - lit(3) * X + lit(2) * Y - lit(3)], [x.addr, y.addr])
    check near(x, -0.618033988749895'f32)
    check near(y, -0.381966011250105'f32)
  block:
    var
      x = 10'f32
      y = 10'f32
    let
      X = term(x.addr)
      Y = term(y.addr)
    check sys([X.sqr + Y, lit(5) * X.sqr - lit(3) * X + lit(2) * Y - lit(3)], [x.addr, y.addr])
    check near(x, 1.61803398874989'f32)
    check near(y, -2.61803398874989'f32)

test "circle x line":
  var x, y: float32
  check circleLineX(1, 2, 3, 3, 3, x, y)
  check near(x, (3 + sqrt(17'f32)) / 2)
  check near(y, (3 + sqrt(17'f32)) / 2)

test "circle x line through the origin, solution at the origin":
  var x, y: float32
  check circleLineX(3, 4, 5, -0.1, -0.1, x, y)
  check abs(x) < 1e-5
  check abs(y) < 1e-5

  check circleLineX(3, 4, 5, 5, 9, x, y)
  check near(x, 7'f32)
  check near(y, 7'f32)

test "two lines through the origin":
  var
    nx1 = 2'f32
    ny1 = 1'f32
    nx2 = 1'f32
    ny2 = -3'f32
    x = 1'f32
    y = 1'f32
  let
    X = term(x.addr)
    Y = term(y.addr)
  check sys([X * term(ny1.addr) - Y * term(nx1.addr),
             X * term(ny2.addr) - Y * term(nx2.addr)],
            [x.addr, y.addr])
  check abs(x) < 1e-10
  check abs(y) < 1e-10

test "large and tiny scale":
  var x, y: float32
  check circleLineX(300, 400, 500, 10, 10, x, y)
  check abs(x) < 1e-6 * 500
  check abs(y) < 1e-6 * 500

  check circleLineX(300, 400, 500, 710, 700, x, y)
  check near(x, 700'f32)
  check near(y, 700'f32)

  check circleLineX(0.0003, 0.0004, 0.0005, 0.0006, 0.0005, x, y)
  check abs(x - 0.0007'f32) < 1e-9
  check abs(y - 0.0007'f32) < 1e-9

test "tangent line to circle, singular jacobian":
  var
    r = 2'f32
    x = 2.3'f32
    y = 1'f32
  let
    X = term(x.addr)
    Y = term(y.addr)
  check sys([X.sqr + Y.sqr - term(r.addr).sqr, X - term(r.addr)], [x.addr, y.addr])
  check near(x, 2'f32)
  check abs(y) < 2e-3

test "circle through 3 points":
  var
    cx = 1'f32
    cy = 2'f32
    r = 1'f32
  check circleThrough3Points(cx.addr, cy.addr, r.addr).solve()
  check near(cx, 2'f32)
  check near(cy, 5/6'f32)
  check near(r, 13/6'f32)

test "overdetermined consistent system":
  var
    x = 3'f32
    y = -1'f32
  let
    X = term(x.addr)
    Y = term(y.addr)
  check sys([X + Y - lit(3), X - Y - lit(1), X.sqr + Y.sqr - lit(5)], [x.addr, y.addr])
  check near(x, 2'f32)
  check near(y, 1'f32)

test "inconsistent system keeps the starting values":
  var x = 3'f32
  check not sys([term(x.addr) - lit(1), term(x.addr) - lit(2)], [x.addr])
  check x == 3'f32

test "underdetermined system":
  var
    x = 0'f32
    y = 0'f32
  check sys([term(x.addr) + term(y.addr) - lit(4)], [x.addr, y.addr])
  check near(x + y, 4'f32)

test "stationary start":
  var x = 0'f32
  check not solve(term(x.addr).sqr - lit(1), x.addr)
  check x == 0'f32

test "undefined residuals":
  var x = -1'f32
  check not solve(sqrt(term(x.addr)) - lit(2), x.addr)
  check x == -1'f32

test "unknowns of very different scales":
  var
    x = 0'f32
    y = 0'f32
  let
    X = term(x.addr)
    Y = term(y.addr)
  check sys([lit(1e6) * X - Y, X + Y - lit(2)], [x.addr, y.addr])
  check near(x, 2'f32 / (1e6'f32 + 1), 1e-4)
  check near(y, 2'f32)

test "chain of 20 unknowns":
  var v = newSeq[float32](20)
  var
    equations: seq[Expression]
    unknowns: seq[ptr float32]
  equations.add term(v[0].addr) - lit(5)
  for i in 0..<19:
    equations.add term(v[i + 1].addr) - term(v[i].addr) - lit(1)
  for t in v.mitems: unknowns.add t.addr
  check sys(equations, unknowns)
  for i in 0..<20:
    check abs(v[i] - float32(5 + i)) < 1e-5

test "far starting guesses give as exact a solution as near ones":
  var
    cx = 0'f32
    cy = 0'f32
    r = 0'f32
  let system = circleThrough3Points(cx.addr, cy.addr, r.addr)
  for start in [[1e5'f32, -1e5, 1e5], [-3000'f32, 5000, -2000], [58986'f32, 4150, -482]]:
    cx = start[0]
    cy = start[1]
    r = start[2]
    check system.solve()
    check near(cx, 2'f32)
    check near(cy, 5/6'f32)
    check near(abs(r), 13/6'f32)

test "tangent circle of a triangle from far guesses":
  var
    px = 1367.5266'f32
    py = 795.48083'f32
    cx = -205.02014'f32
    cy = 3204.8271'f32
    r = -2434.577'f32
  check tangentCircleSystem(px.addr, py.addr, cx.addr, cy.addr, r.addr).solve()
  check isTangentCircle(px, py, cx, cy, r)

test "exact solution reached in a few steps":
  var
    x = 0.75963116'f32
    y = 0.8600098'f32
    u = -2.2838223'f32
    v = 0.74419916'f32
    s = 1.070804'f32
    t = 1.1176131'f32
  let
    X = term(x.addr)
    Y = term(y.addr)
    U = term(u.addr)
    V = term(v.addr)
    S = term(s.addr)
    T = term(t.addr)
  check sys([X.sqr + Y.sqr - lit(1), U.sqr + V.sqr - lit(1), S.sqr + T.sqr - lit(1), Y,
             (U - X).sqr + (V - Y).sqr - lit(3), (S - X).sqr + (T - Y).sqr - lit(3)],
            [x.addr, y.addr, u.addr, v.addr, s.addr, t.addr])
  check abs(y) < 1e-6
  check near(x, 1'f32)
  check near(u, -0.5'f32)
  check near(abs(v), sqrt(3'f32) / 2)

test "random starting guesses":
  var
    cx = 0'f32
    cy = 0'f32
    r = 0'f32
  let circle = circleThrough3Points(cx.addr, cy.addr, r.addr)
  randomize(11)
  for i in 1..300:
    cx = guess(2)
    cy = guess(0)
    r = guess(0)
    check circle.solve()
    for p in threePoints:
      check abs(sqrt((cx - p[0]) ^ 2 + (cy - p[1]) ^ 2) - abs(r)) < 1e-3

  randomize(7)
  for i in 1..300:
    var
      px = guess(940)
      py = guess(680)
      cx = guess(940)
      cy = guess(580)
      r = guess(0)
    check tangentCircleSystem(px.addr, py.addr, cx.addr, cy.addr, r.addr).solve()
    check isTangentCircle(px, py, cx, cy, r)
