import std/[math, fenv]
import ./expressions
import ../core/vectors

export expressions

type
  EquationSystem* = ref object
    equations*: seq[Expression]
      ## each expression is either `f(x)`, meaning `f(x) = 0`, or a relation `a = b`
    unknowns*: seq[ptr Float]


proc evalResiduals(s: EquationSystem, residual, scale: var seq[Float]) =
  for i, e in s.equations:
    residual[i] = e.eval(scale[i])


proc error(residual: seq[Float], weights: seq[float64]): float64 =
  for i, r in residual:
    let v = float64(r) * weights[i]
    result += v * v


proc excess(residual: seq[Float], weights, limits: seq[float64]): float64 =
  ## sum of squared fractions of the allowed errors of the equations
  for i, r in residual:
    if limits[i] > 0:
      let e = float64(r) * weights[i] / limits[i]
      result += e * e


proc withinLimits(residual: seq[Float], weights, limits: seq[float64]): bool =
  result = true
  for i, r in residual:
    if not (abs(float64(r) * weights[i]) <= limits[i]):
      return false


proc solveLinear(a: var seq[float64], b, x: var seq[float64]): bool =
  ## solves `a` · x = `b`, `a` is a square row-major matrix destroyed in process,
  ## returns false if `a` is singular
  let n = b.len

  for k in 0..<n:
    var pivot = k
    for i in k + 1..<n:
      if abs(a[i*n + k]) > abs(a[pivot*n + k]): pivot = i

    if a[pivot*n + k] == 0: return false

    if pivot != k:
      for j in k..<n: swap a[k*n + j], a[pivot*n + j]
      swap b[k], b[pivot]

    for i in k + 1..<n:
      let f = a[i*n + k] / a[k*n + k]
      for j in k + 1..<n: a[i*n + j] -= f * a[k*n + j]
      b[i] -= f * b[k]

  for i in countdown(n - 1, 0):
    for j in i + 1..<n: b[i] -= a[i*n + j] * x[j]
    x[i] = b[i] / a[i*n + i]

  result = true


proc solve*(s: EquationSystem, tol = 1e-5, maxIter = 100): bool =
  ## Seeks values of `s.unknowns` that make all `s.equations` zero, starting from their current values.
  ## The values are changed in place and restored if no solution is found.
  ## `tol` is relative: an equation is zero when its value is `tol` times smaller than the magnitudes of the terms it is computed from.
  ## The values are made more exact than that while rounding errors allow, so `tol` only decides between success and failure
  let
    n = s.unknowns.len
    m = s.equations.len

  var
    start = newSeq[Float](n)
    x = newSeq[Float](n)
    ders = newSeq[seq[Expression]](m)
      ## derivatives of equations over unknowns
    residual = newSeq[Float](m)
    scale = newSeq[Float](m)
    noise = newSeq[float64](m)
      ## level of rounding errors of each weighted residual, caused by rounding of the operations and of the unknowns
    limits = newSeq[float64](m)
      ## allowed errors of weighted residuals
    weights = newSeq[float64](m)
      ## either `fixedWeights` or inverse norms of the rows of the jacobi matrix
    fixedWeights = newSeq[float64](m)
      ## inverse scales of the equations at the starting point
    stalls: array[2, seq[Float]]
      ## points where the search got stuck with each weighting of the equations, empty until then
    weighted = newSeq[float64](m)
    change = newSeq[float64](m)
      ## predicted change of each weighted residual by the trial step
    jacobi = newSeq[float64](m * n)
    normal = newSeq[float64](n * n)
    mat = newSeq[float64](n * n)
    g = newSeq[float64](n)
    step = newSeq[float64](n)

  for j, u in s.unknowns:
    start[j] = u[]
    x[j] = u[]

  var
    mu = 0.001
      ## damping of Levenberg-Marquardt trials, in units of the scaled normal matrix
    bySensitivity = true
      ## weights are the inverse norms of the jacobi rows, not `fixedWeights`
    switched = false
      ## the weights were switched since the last accepted step
    iter = 0
    solved = false

  for i, e in s.equations:
    for u in s.unknowns:
      ders[i].add e.der(u)

    if e == `a=b`:
      # a relation is satisfied when its sides are within the rounding of each other, not when their difference is zero
      fixedWeights[i] = 1

  while true:
    s.evalResiduals(residual, scale)
    var err = 0.0

    for i, dersRow in ders:
      var
        inputNoise = 0.0
        sensitivity = 0.0
      for j, d in dersRow:
        let v = float64(d.eval)
        jacobi[i*n + j] = v
        inputNoise += abs(v) * abs(float64(s.unknowns[j][]))
        sensitivity += v * v

      if fixedWeights[i] == 0:
        let equationScale = float64(scale[i]) + epsilon(Float) * inputNoise
        if equationScale > 0:
          fixedWeights[i] = 1 / equationScale

      if bySensitivity:
        # weighted this way a residual is the distance to the point where its equation alone is satisfied
        weights[i] = (if sensitivity > 0: 1 / sqrt(sensitivity) else: 1)
      else:
        weights[i] = fixedWeights[i]
      weighted[i] = float64(residual[i]) * weights[i]
      err += weighted[i] * weighted[i]
      noise[i] = epsilon(Float) * (float64(scale[i]) + inputNoise) * weights[i]

    if err != err or err == Inf:
      break

    if err == 0:
      # the residuals are exactly zero, so the unknowns are exactly a solution and the rounding of the equations doesn't allow to improve it
      solved = true
      break

    # errors of equations are compared with each other through their sum, so an error below the rounding of the sum can't be improved
    let resolution = sqrt(2 * float(m) * epsilon(float64) * err)

    for i in 0..<m:
      limits[i] = tol * float64(scale[i]) * weights[i] + noise[i] + resolution
    solved = residual.withinLimits(weights, limits)
    let excessNow = residual.excess(weights, limits)

    for i in 0..<m:
      for j in 0..<n: jacobi[i*n + j] *= weights[i]

    for a in 0..<n:
      for b in a..<n:
        var v = 0.0
        for i in 0..<m: v += jacobi[i*n + a] * jacobi[i*n + b]
        normal[a*n + b] = v
        normal[b*n + a] = v

    # a single scale for all unknowns, so that damping doesn't depend on the scale of the sketch
    var normalScale = 0.0
    for a in 0..<n:
      var v = 0.0
      for i in 0..<m: v += jacobi[i*n + a] * weighted[i]
      g[a] = v
      normalScale += normal[a*n + a]
    let scaling = if normalScale > 0: sqrt(float(n) / normalScale) else: 1.0
    for k in 0..<n*n: normal[k] *= scaling * scaling

    var accepted = false
    block trials:
      for trial in 0..<50:
        # the first trial is an undamped Newton step, then damping is increased until the step is good
        let damping = if trial == 0: 0.0 else: mu * 2.0^(trial - 1)
        for k in 0..<n*n: mat[k] = normal[k]
        for a in 0..<n:
          mat[a*n + a] += damping
          step[a] = -g[a] * scaling

        if not solveLinear(mat, step, step):
          if trial == 0: continue
          break trials

        var
          step2 = 0.0
          moved = false
        for a in 0..<n:
          step[a] *= scaling
          step2 += step[a] * step[a]

        # predicted decrease of the error sum by a step of the damped Gauss-Newton method, multiplied by 2
        var dL = 2 * damping * step2 / (scaling * scaling)
        for i in 0..<m:
          var v = 0.0
          for j in 0..<n: v += jacobi[i*n + j] * step[j]
          change[i] = v
          dL += v * v

        # rounding errors of the equations are bigger than what the Newton step can improve
        if trial == 0:
          var anythingToGain = false
          for i in 0..<m:
            if abs(weighted[i]) > resolution and change[i] * change[i] > noise[i] * noise[i]:
              anythingToGain = true
              break
          if not anythingToGain:
            break trials

        for j, u in s.unknowns:
          u[] = x[j] + step[j]
          moved = moved or u[] != x[j]

        if not moved:
          break trials
          # the Newton step is below the rounding of the unknowns, the unknowns can't be moved closer to the solution

        s.evalResiduals(residual, scale)
        let
          dF = err - residual.error(weights)
          trialSolved = residual.withinLimits(weights, limits)
        var good = dF > 0

        if trialSolved:
          # changes of the error sum near a solution are smaller than the rounding errors of the equations,
          # so a solution is taken whatever the sum says and two solutions are compared by their allowed errors
          if solved: good = residual.excess(weights, limits) < excessNow
          else: good = true
        elif solved:
          # a found solution is never exchanged for a point that is not a solution
          good = false

        if good:
          if trial > 0:
            let t = 2 * dF / dL - 1
            mu = damping * max(1/3, 1 - t*t*t)
          for j, u in s.unknowns: x[j] = u[]
          accepted = true
          break trials
        else:
          for j, u in s.unknowns: u[] = x[j]

    if not accepted:
      if solved or switched: break
      # each weighting of the equations has its own points where the search gets stuck, so the other one is tried from there,
      # unless the search returned to a point where it was already stuck with the current one
      let k = ord(bySensitivity)
      var revisited = stalls[k].len > 0
      for j in 0..<n: revisited = revisited and abs(x[j] - stalls[k][j]) <= 1e-3 * (1 + abs(x[j]))
      if revisited: break
      stalls[k] = x
      bySensitivity = not bySensitivity
      switched = true
      mu = 0.001
      continue
    switched = false
    if iter >= maxIter: break
    inc iter

  if not solved:
    for j, u in s.unknowns: u[] = start[j]
  result = solved


proc solve*(e: Expression, x: ptr Float, tol = 1e-5, maxIter = 100): bool =
  ## Solves `e(x) = 0` for a single unknown, starting from its current value
  EquationSystem(equations: @[e], unknowns: @[x]).solve(tol, maxIter)
