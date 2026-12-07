import std/[math, random, unittest]
import sigeo/core, sigeo/solver/[expressions, equations]


proc sys(equations: openArray[Expression], unknowns: openArray[ptr Float]): bool =
  EquationSystem(equations: @equations, unknowns: @unknowns).solve()

proc near(a, b: Float, eps = 1e-5): bool =
  abs(a - b) <= eps * max(1'f64, abs(b))

proc len2(x, y: Expression): Expression = x.sqr + y.sqr

proc tangentToLine(cx, cy, r, ax, ay, bx, by: Expression): Expression =
  ## the circle of radius `r` and center `(cx, cy)` is tangent to the line through points `a` and `b`
  let
    ux = bx - ax
    uy = by - ay
  ((cx - ax) * uy - (cy - ay) * ux).sqr - r.sqr * len2(ux, uy)

const threePoints = [(0'f64, 0'f64), (4'f64, 0'f64), (2'f64, 3'f64)]

proc circleThrough3Points(cx, cy, r: ptr Float): EquationSystem =
  ## circle with center `(cx, cy)` and radius `r`
  let
    Cx = term(cx)
    Cy = term(cy)
    R = term(r)
  result = EquationSystem(unknowns: @[cx, cy, r])
  for p in threePoints:
    result.equations.add len2(lit(p[0]) - Cx, lit(p[1]) - Cy) - R.sqr

proc tangentCircleSystem(px, py, cx, cy, r: ptr Float): EquationSystem =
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
      len2(X - lit(790), Y - lit(780)) - lit(380'f64 * 380),
      len2(X - lit(1090), Y - lit(780)) - lit(380'f64 * 380),
      tangentToLine(Cx, Cy, R, lit(790), lit(780), lit(1090), lit(780)),
      tangentToLine(Cx, Cy, R, lit(790), lit(780), X, Y),
      tangentToLine(Cx, Cy, R, lit(1090), lit(780), X, Y)])

proc isTangentCircle(px, py, cx, cy, r: Float): bool =
  ## checks the triangle of `tangentCircleSystem` by float64 distances, independently of the solver
  proc sideLength(ax, ay: Float): float64 = sqrt((float64(px) - ax) ^ 2 + (float64(py) - ay) ^ 2)
  proc distanceToLine(ax, ay, bx, by: Float): float64 =
    let
      ux = float64(bx) - ax
      uy = float64(by) - ay
    abs((float64(cx) - ax) * uy - (float64(cy) - ay) * ux) / sqrt(ux * ux + uy * uy)
  let radius = float64(abs(r))
  result = abs(sideLength(790, 780) - 380) < 1e-3 and abs(sideLength(1090, 780) - 380) < 1e-3
  for (ax, ay, bx, by) in [(790'f64, 780'f64, 1090'f64, 780'f64), (790'f64, 780'f64, px, py), (1090'f64, 780'f64, px, py)]:
    result = result and abs(distanceToLine(ax, ay, bx, by) - radius) < 1e-3 * radius

proc guess(base: Float): Float =
  ## `base` plus a random offset within the spread of the starting guesses in sketches
  base + rand(-150'f64..150'f64)

proc circleLineX(cx, cy, r, x0, y0: Float, x, y: var Float): bool =
  x = x0
  y = y0
  let
    X = term(x.addr)
    Y = term(y.addr)
    onCircle = (X - lit(cx)).sqr + (Y - lit(cy)).sqr - lit(r).sqr
  sys([onCircle, X - Y], [x.addr, y.addr])


test "f(x) = 0 for one unknown":
  var x = 1'f64
  check solve(term(x.addr).sqr - lit(2), x.addr)
  check x.near sqrt(2'f64)

  check solve(lit(1) / term(x.addr) - lit(4), x.addr)
  check x.near 0.25'f64

  check solve(abs(term(x.addr)) - lit(3), x.addr)
  check x.near 3'f64

test "relation a = b":
  var x = 1'f64
  check solve(`a=b`[term(x.addr).sqr, lit(2)], x.addr)
  check x.near sqrt(2'f64)

test "sympy nsolve docs example":
  var
    x = -1'f64
    y = 1'f64
  let
    X = term(x.addr)
    Y = term(y.addr)
  check sys([lit(3) * X.sqr - lit(2) * Y.sqr - lit(1),
             X.sqr - lit(2) * X + Y.sqr + lit(2) * Y - lit(8)],
            [x.addr, y.addr])
  check near(x, -1.19287309935246'f64)
  check near(y, 1.27844411169911'f64)

test "mpmath findroot docs example":
  block:
    var
      x = 0'f64
      y = 0'f64
    let
      X = term(x.addr)
      Y = term(y.addr)
    check sys([X.sqr + Y, lit(5) * X.sqr - lit(3) * X + lit(2) * Y - lit(3)], [x.addr, y.addr])
    check near(x, -0.618033988749895'f64)
    check near(y, -0.381966011250105'f64)
  block:
    var
      x = 10'f64
      y = 10'f64
    let
      X = term(x.addr)
      Y = term(y.addr)
    check sys([X.sqr + Y, lit(5) * X.sqr - lit(3) * X + lit(2) * Y - lit(3)], [x.addr, y.addr])
    check near(x, 1.61803398874989'f64)
    check near(y, -2.61803398874989'f64)

test "circle x line":
  var x, y: Float
  check circleLineX(1, 2, 3, 3, 3, x, y)
  check near(x, (3 + sqrt(17'f64)) / 2)
  check near(y, (3 + sqrt(17'f64)) / 2)

test "circle x line through the origin, solution at the origin":
  var x, y: Float
  check circleLineX(3, 4, 5, -0.1, -0.1, x, y)
  check abs(x) < 1e-5
  check abs(y) < 1e-5

  check circleLineX(3, 4, 5, 5, 9, x, y)
  check near(x, 7'f64)
  check near(y, 7'f64)

test "two lines through the origin":
  var
    nx1 = 2'f64
    ny1 = 1'f64
    nx2 = 1'f64
    ny2 = -3'f64
    x = 1'f64
    y = 1'f64
  let
    X = term(x.addr)
    Y = term(y.addr)
  check sys([X * term(ny1.addr) - Y * term(nx1.addr),
             X * term(ny2.addr) - Y * term(nx2.addr)],
            [x.addr, y.addr])
  check abs(x) < 1e-10
  check abs(y) < 1e-10

test "large and tiny scale":
  var x, y: Float
  check circleLineX(300, 400, 500, 10, 10, x, y)
  check abs(x) < 1e-6 * 500
  check abs(y) < 1e-6 * 500

  check circleLineX(300, 400, 500, 710, 700, x, y)
  check near(x, 700'f64)
  check near(y, 700'f64)

  check circleLineX(0.0003, 0.0004, 0.0005, 0.0006, 0.0005, x, y)
  check abs(x - 0.0007'f64) < 1e-9
  check abs(y - 0.0007'f64) < 1e-9

test "tangent line to circle, singular jacobian":
  var
    r = 2'f64
    x = 2.3'f64
    y = 1'f64
  let
    X = term(x.addr)
    Y = term(y.addr)
  check sys([X.sqr + Y.sqr - term(r.addr).sqr, X - term(r.addr)], [x.addr, y.addr])
  check near(x, 2'f64)
  check abs(y) < 2e-2

test "circle through 3 points":
  var
    cx = 1'f64
    cy = 2'f64
    r = 1'f64
  check circleThrough3Points(cx.addr, cy.addr, r.addr).solve()
  check near(cx, 2'f64)
  check near(cy, 5/6'f64)
  check near(r, 13/6'f64)

test "overdetermined consistent system":
  var
    x = 3'f64
    y = -1'f64
  let
    X = term(x.addr)
    Y = term(y.addr)
  check sys([X + Y - lit(3), X - Y - lit(1), X.sqr + Y.sqr - lit(5)], [x.addr, y.addr])
  check x.near 2'f64
  check y.near 1'f64

test "inconsistent system keeps the starting values":
  var x = 3'f64
  check not sys([term(x.addr) - lit(1), term(x.addr) - lit(2)], [x.addr])
  check x == 3'f64

test "underdetermined system":
  var
    x = 0'f64
    y = 0'f64
  check sys([term(x.addr) + term(y.addr) - lit(4)], [x.addr, y.addr])
  check near(x + y, 4'f64)

test "stationary start":
  var x = 0'f64
  check not solve(term(x.addr).sqr - lit(1), x.addr)
  check x == 0'f64

test "undefined residuals":
  var x = -1'f64
  check not solve(sqrt(term(x.addr)) - lit(2), x.addr)
  check x == -1'f64

test "unknowns of very different scales":
  var
    x = 0'f64
    y = 0'f64
  let
    X = term(x.addr)
    Y = term(y.addr)
  check sys([lit(1e6) * X - Y, X + Y - lit(2)], [x.addr, y.addr])
  check near(x, 2'f64 / (1e6'f64 + 1), 1e-4)
  check near(y, 2'f64)

test "chain of 20 unknowns":
  var v = newSeq[Float](20)
  var
    equations: seq[Expression]
    unknowns: seq[ptr Float]
  equations.add term(v[0].addr) - lit(5)
  for i in 0..<19:
    equations.add term(v[i + 1].addr) - term(v[i].addr) - lit(1)
  for t in v.mitems: unknowns.add t.addr
  check sys(equations, unknowns)
  for i in 0..<20:
    check abs(v[i] - Float(5 + i)) < 1e-5

test "far starting guesses give as exact a solution as near ones":
  var
    cx = 0'f64
    cy = 0'f64
    r = 0'f64
  let system = circleThrough3Points(cx.addr, cy.addr, r.addr)
  for start in [[1e5'f64, -1e5, 1e5], [-3000'f64, 5000, -2000], [58986'f64, 4150, -482]]:
    cx = start[0]
    cy = start[1]
    r = start[2]
    check system.solve()
    check near(cx, 2'f64)
    check near(cy, 5/6'f64)
    check near(abs(r), 13/6'f64)

test "tangent circle of a triangle from far guesses":
  var
    px = 1367.5266'f64
    py = 795.48083'f64
    cx = -205.02014'f64
    cy = 3204.8271'f64
    r = -2434.577'f64
  check tangentCircleSystem(px.addr, py.addr, cx.addr, cy.addr, r.addr).solve()
  check isTangentCircle(px, py, cx, cy, r)

test "exact solution reached in a few steps":
  var
    x = 0.75963116'f64
    y = 0.8600098'f64
    u = -2.2838223'f64
    v = 0.74419916'f64
    s = 1.070804'f64
    t = 1.1176131'f64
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
  check near(x, 1'f64)
  check near(u, -0.5'f64)
  check near(abs(v), sqrt(3'f64) / 2)

test "random starting guesses":
  var
    cx = 0'f64
    cy = 0'f64
    r = 0'f64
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
