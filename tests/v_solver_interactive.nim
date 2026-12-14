## Interactive sketch solver: build a geometry in the running app without changing the code.
##
## Tools available:
## - Select: drag free points; dragging an arc end or a circle edge changes the radius.
##   The "Drag: from start" button toggles whether every trial of a drag is solved
##   from the state before the drag started or from the previous state
## - Point: place a point
## - Line: click two points (new points are created when clicked on empty space)
## - Circle: click the center, then a point on the circumference
## - Arc: click the center, then the start, then the end of the arc;
##   the ends are control points like any other point
## - Ellipse arc: click the center, then a point fixing the horizontal half axis,
##   then a point fixing the vertical half axis
## - Fix: click a point or a curve to fix or free it (fixed points and curves are orange)
## - Coincident: click two points to merge them
## - Point on curve: click a point, then a line or a circle
## - Tangent: click a line and a circle in any order
## - Distance: click two points to fix the distance between them
##
## Every change solves the constraint system immediately;

import std/math
import pkg/[sigui, vmath, chroma]
import pkg/sigui/rendering/current_backend
import pkg/rice/[primitives, antialiasing, contextutils]
import pkg/toscel
import sigeo/core
import ./common_solver


type
  ToolMode = enum
    tmSelect
    tmPoint
    tmLine
    tmCircle
    tmArc
    tmEllipseArc
    tmFix
    tmCoincident
    tmOnCurve
    tmTangent
    tmDistance

  SketchCanvas* = ref object of Uiobj
    aafb: AntialiasedFramebuffer
      ## the sketch is drawn into a multisampled buffer, then composited onto the window

registerComponent SketchCanvas


const
  pointColorFree = color(0.35, 0.75, 1.0)
  fixedColor = color(0.95, 0.75, 0.3)
  curveColor = color(0.5, 0.9, 0.55)
  pickRadius = 12'f32
  curvePickRadius = 8'f32

var
  selectBtn, pointBtn, lineBtn, circleBtn, arcBtn, ellipseArcBtn, fixBtn, coincidentBtn, onCurveBtn, tangentBtn, dragModeBtn: Button

var
  sketch = newSketch()
  mode = tmSelect.property
  statusText = "click a point to start".property
  statusColor = color(0.6, 0.6, 0.6).property
  pendingPoint: SketchPoint
  pendingCurve: SketchCurve
  dragged: SketchPoint
  dragRadius: SketchCurve
    ## circle whose radius is dragged by the mouse
  dragSnapshot: seq[Float]
    ## system state before the drag started, restored before each trial solve
  dragFromStart = false.property
    ## solve each drag trial from the drag start snapshot, or from the previous state


func vec3(p: Vec2): Vec3 = vec3(p.x, p.y, 0)
func vec3(p: SketchPoint): Vec3 = vec3(p.x.float32, p.y.float32, 0)

func distance(a, b: SketchPoint): float64 =
  hypot(a.x - b.x, a.y - b.y)


proc sampleCurve(curve: SketchCurve): seq[Vec2] =
  ## points along an arc or an ellipse arc, as a user would see them
  if curve.kind notin {ckArc, ckEllipseArc}:
    return
  let
    a0 =
      if curve.kind == ckArc:
        arctan2(curve.p1.y - curve.center.y, curve.p1.x - curve.center.x)
      else:
        curve.a0
    a1raw =
      if curve.kind == ckArc:
        arctan2(curve.p2.y - curve.center.y, curve.p2.x - curve.center.x)
      else:
        curve.a1
    a1 = (if a1raw > a0: a1raw else: a1raw + 2 * Pi)
    rx = if curve.kind == ckArc: distance(curve.p1, curve.center) else: curve.rx
    ry = if curve.kind == ckArc: rx else: curve.ry
  for i in 0 .. 48:
    let t = a0 + (a1 - a0) * (i.float64 / 48)
    result.add vec2(
      (curve.center.x + rx * cos(t)).float32,
      (curve.center.y + ry * sin(t)).float32,
    )

method drawInner*(this: SketchCanvas, ctx: DrawContext) =
  let raw = ctx.RiceDrawContext.raw

  # the canvas is the bottom layer covering the whole window, so the buffer
  # can be cleared with the window background and blitted over it
  let win = this.root.UiWindow
  if this.aafb == nil:
    this.aafb = ctx.RiceDrawContext.raw.newAntialiasedFrameBuffer(raw.fboSize)
  raw.resize(this.aafb, raw.fboSize)
  ctx.RiceDrawContext.raw.drawInside this.aafb:
    glClearColor(win.clearColor.r, win.clearColor.g, win.clearColor.b, win.clearColor.a)
    glClear(GlColorBufferBit)

    for curve in sketch.curves:
      let color = if curve.isFixed: fixedColor else: curveColor
      case curve.kind
      of ckLine:
        raw.fillCapsule(curve.a.vec3, curve.b.vec3, 2, color)
      of ckCircle:
        if curve.radius > eps:
          raw.drawCircle(curve.center.vec3, curve.radius.float32, 2, color)
      of ckArc, ckEllipseArc:
        let pts = sampleCurve(curve)
        for i in 0 ..< pts.high:
          raw.fillCapsule(vec3(pts[i]), vec3(pts[i + 1]), 2, color)

    for p in sketch.points:
      let
        isFree = not p.fixed
        color = if isFree: pointColorFree else: fixedColor
      raw.fillCircle(p.vec3, (if p == dragged: 7'f32 else: 4.5'f32), color)
      if isFree and p != dragged:
        raw.drawCircle(p.vec3, 7'f32, 1.5, color)


proc pointAt(pos: Vec2, maxDist = pickRadius): SketchPoint =
  var bestDist = maxDist.float64
  for p in sketch.points:
    let d = hypot(p.x - pos.x.float64, p.y - pos.y.float64)
    if d < bestDist:
      bestDist = d
      result = p


proc curveAt(pos: Vec2, maxDist = curvePickRadius): SketchCurve =
  proc distToSegment(p, a, b: Vec2): float32 =
    let ab = b - a
    let t = clamp((p - a) * ab / (ab * ab), 0'f32, 1'f32)
    (p - (a + ab * t)).length

  var bestDist = maxDist.float64
  for curve in sketch.curves:
    var d: float64
    case curve.kind
    of ckLine:
      # todo: [signed] distance to line in sigeo
      d = distToSegment(pos, vec2(curve.a.x.float32, curve.a.y.float32), vec2(curve.b.x.float32, curve.b.y.float32)).float64
    of ckCircle:
      # todo: [signed] distance to circle in sigeo
      d = abs(hypot(curve.center.x - pos.x.float64, curve.center.y - pos.y.float64) - curve.radius)
    of ckArc, ckEllipseArc:
      # todo: [signed] distance to curves in sigeo
      d = maxDist.float64 + 1
      for pt in sampleCurve(curve):
        d = min(d, (pos - pt).length.float64)
    if d < bestDist:
      bestDist = d
      result = curve


proc pointOrNew(pos: Vec2): SketchPoint =
  result = pointAt(pos)
  if result == nil:
    result = addPoint(sketch, pos.x.float64, pos.y.float64)


proc updateStatus() =
  let solved = sketch.solve()
  let pendingHint =
    if pendingPoint != nil: " - now click the second element"
    elif pendingCurve != nil: " - now click the other curve"
    else: ""
  statusText[] = (if solved: "solved" else: "not solved") & pendingHint
  statusColor[] = if solved: color(0.5, 0.9, 0.55) else: color(1.0, 0.5, 0.4)


proc selectMode(m: ToolMode) =
  mode[] = m
  pendingPoint = nil
  pendingCurve = nil


proc clearSketch() =
  sketch = newSketch()
  pendingPoint = nil
  pendingCurve = nil
  dragged = nil
  updateStatus()


proc handleCanvasPress(pos: Vec2) =
  # a drag released over the panel may leave the point held
  if dragged != nil:
    dragged.held = false
    dragged = nil
  if dragRadius != nil:
    dragRadius.radiusHeld = false
    dragRadius = nil
  case mode[]
  of tmSelect:
    let p = pointAt(pos)
    if p != nil and not p.fixed:
      dragged = p
      dragged.held = true
    else:
      let c = curveAt(pos, pickRadius)
      if c != nil and c.kind == ckCircle:
        dragRadius = c
        c.radiusHeld = true
    if dragged != nil or dragRadius != nil:
      dragSnapshot = sketch.snapshot()

  of tmPoint:
    discard addPoint(sketch, pos.x.float64, pos.y.float64)
    updateStatus()

  of tmLine:
    let p = pointOrNew(pos)
    if pendingPoint == nil: pendingPoint = p
    else:
      if p != pendingPoint: discard addLine(sketch, pendingPoint, p)
      pendingPoint = nil
      updateStatus()

  of tmCircle:
    if pendingPoint == nil: pendingPoint = pointOrNew(pos)
    else:
      let
        c = pendingPoint
        r = hypot(pos.x.float64 - c.x, pos.y.float64 - c.y)
      if r > 2: discard addCircle(sketch, c, r)
      pendingPoint = nil
      updateStatus()

  of tmArc:
    if pendingPoint == nil:
      pendingPoint = pointOrNew(pos)
    elif pendingCurve == nil:
      let p1 = pointOrNew(pos)
      if distance(p1, pendingPoint) > 2:
        pendingCurve = addArc(sketch, pendingPoint, p1, p1)
    else:
      pendingCurve.p2 = pointOrNew(pos)
      pendingPoint = nil
      pendingCurve = nil
      updateStatus()

  of tmEllipseArc:
    if pendingPoint == nil:
      pendingPoint = pointOrNew(pos)
    elif pendingCurve == nil:
      let
        c = pendingPoint
        dx = pos.x.float64 - c.x
        dy = pos.y.float64 - c.y
      let rx = max(abs(dx), 1.0)
      pendingCurve = addEllipseArc(sketch, c, rx, rx, arctan2(dy, dx), arctan2(dy, dx))
    else:
      let ellipse = pendingCurve
      ellipse.ry = max(abs(pos.y.float64 - ellipse.center.y), 1.0)
      ellipse.a1 = arctan2(pos.y.float64 - ellipse.center.y, pos.x.float64 - ellipse.center.x)
      pendingPoint = nil
      pendingCurve = nil
      updateStatus()

  of tmFix:
    let p = pointAt(pos)
    if p != nil: p.fixed = not p.fixed
    else:
      let curve = curveAt(pos)
      if curve != nil: setFixed(curve, not curve.isFixed)
    updateStatus()

  of tmCoincident:
    let p = pointOrNew(pos)
    if pendingPoint == nil: pendingPoint = p
    else:
      if p != pendingPoint: addCoincident(sketch, pendingPoint, p)
      pendingPoint = nil
      updateStatus()

  of tmOnCurve:
    if pendingPoint == nil: pendingPoint = pointOrNew(pos)
    else:
      let curve = curveAt(pos)
      if curve != nil and curve.kind != ckEllipseArc: addPointOnCurve(sketch, pendingPoint, curve)
      pendingPoint = nil
      updateStatus()

  of tmTangent:
    let curve = curveAt(pos)
    if curve != nil:
      if pendingCurve == nil: pendingCurve = curve
      else:
        let (line, circle) =
          if pendingCurve.kind == ckLine and curve.isCircle: (pendingCurve, curve)
          elif pendingCurve.isCircle and curve.kind == ckLine: (curve, pendingCurve)
          else: (nil, nil)
        if line != nil: addTangent(sketch, line, circle)
        pendingCurve = nil
        updateStatus()

  of tmDistance:
    let p = pointOrNew(pos)
    if pendingPoint == nil: pendingPoint = p
    else:
      let d = distance(pendingPoint, p)
      if d > eps: addDistance(sketch, pendingPoint, p, d)
      pendingPoint = nil
      updateStatus()


proc handleCanvasRelease() =
  if dragged != nil or dragRadius != nil:
    if dragged != nil:
      dragged.held = false
      dragged = nil
    if dragRadius != nil:
      dragRadius.radiusHeld = false
      dragRadius = nil
    dragSnapshot.setLen 0
    updateStatus()


proc handleCanvasMove(pos: Vec2) =
  # from the drag start: each trial is solved from the snapshot, so a failed
  # trial doesn't accumulate errors in the geometry; incremental: from the
  # previous state, the sketch drifts with the mouse
  if dragged != nil:
    if dragFromStart[]: sketch.restore(dragSnapshot)
    dragged.x = pos.x.float64
    dragged.y = pos.y.float64
    discard sketch.solve()
  elif dragRadius != nil:
    if dragFromStart[]: sketch.restore(dragSnapshot)
    dragRadius.radius = hypot(pos.x.float64 - dragRadius.center.x, pos.y.float64 - dragRadius.center.y)
    discard sketch.solve()


let win =
  when defined(headless): newHeadlessUiWindow(size = ivec2(1280, 800))
  else: newUiWindow(size = ivec2(1280, 800), title = "sigeo interactive sketch solver")

win.makeLayout:
  this.clearColor = color(0.13, 0.13, 0.13)

  - SketchCanvas() as canvas:
    this.fill(parent)

    - MouseArea(acceptedButtons = {MouseButton.left}) as canvasMouse:
      this.fill(parent)

      on this.mouseButton:
        # mouseButton emits even when a component above (the panel) handled the
        # event, this.pressed[] is true only when the canvas itself consumed it
        if e.pressed:
          if this.pressed[]: handleCanvasPress(root.mouseState.pos)
        else: handleCanvasRelease()
        redraw this

      on this.moved:
        handleCanvasMove(e.pos)
        redraw this

  - Panel(header = "Sketch"):
    this.x[] = 12'f32
    this.y[] = 12'f32

    - Layout(col(), gap = 6):
      # todo: panel auto minSize
      parent.w[] = binding: this.w[] + padding_default_horizontal * 4
      parent.h[] = binding: this.h[] + padding_default_vertical * 4 + fontSize_default

      - Button(text = "Select (drag points)") as (selectBtn):
        accent = binding: mode[] == tmSelect
        on this.clicked: selectMode tmSelect

      - Button(text = "Point") as (pointBtn):
        accent = binding: mode[] == tmPoint
        on this.clicked: selectMode tmPoint

      - Button(text = "Line (two points)") as (lineBtn):
        accent = binding: mode[] == tmLine
        on this.clicked: selectMode tmLine

      - Button(text = "Circle (center + radius)") as (circleBtn):
        accent = binding: mode[] == tmCircle
        on this.clicked: selectMode tmCircle

      - Button(text = "Arc (3 clicks)") as (arcBtn):
        accent = binding: mode[] == tmArc
        on this.clicked: selectMode tmArc

      - Button(text = "Ellipse arc (3 clicks)") as (ellipseArcBtn):
        accent = binding: mode[] == tmEllipseArc
        on this.clicked: selectMode tmEllipseArc

      - Button(text = "Fix / unfix") as (fixBtn):
        accent = binding: mode[] == tmFix
        on this.clicked: selectMode tmFix

      - Button(text = "Coincident (two points)") as (coincidentBtn):
        accent = binding: mode[] == tmCoincident
        on this.clicked: selectMode tmCoincident

      - Button(text = "Point on curve") as (onCurveBtn):
        accent = binding: mode[] == tmOnCurve
        on this.clicked: selectMode tmOnCurve

      - Button(text = "Tangent (line + circle)") as (tangentBtn):
        accent = binding: mode[] == tmTangent
        on this.clicked: selectMode tmTangent

      - Button(text = "Distance (two points)"):
        accent = binding: mode[] == tmDistance
        on this.clicked: selectMode tmDistance

      - Button() as (dragModeBtn):
        text = binding: (if dragFromStart[]: "Drag: from start" else: "Drag: incremental")
        on this.clicked: dragFromStart[] = not dragFromStart[]

      - Button(text = "Clear sketch"):
        on this.clicked: clearSketch()

      - Label():
        text = binding: statusText[]
        color = binding: statusColor[]


when defined(headless):
  import std/[os, sequtils]

  createDir "local_screenshots/v_solver_interactive"
  win.saveScreenshot("local_screenshots/v_solver_interactive/01_empty.png")

  win.clickAt(pointBtn)
  win.mouseClick(vec2(400, 200))
  win.mouseClick(vec2(760, 180))
  win.frame()

  win.clickAt(lineBtn)
  win.mouseClick(vec2(400, 200))
  win.mouseClick(vec2(760, 180))
  win.saveScreenshot("local_screenshots/v_solver_interactive/02_line.png")

  win.clickAt(circleBtn)
  win.mouseClick(vec2(560, 480))
  win.mouseClick(vec2(560, 640))
  win.saveScreenshot("local_screenshots/v_solver_interactive/03_circle.png")

  win.clickAt(tangentBtn)
  win.mouseClick(vec2(580, 190))
  win.mouseClick(vec2(560, 320))
  win.saveScreenshot("local_screenshots/v_solver_interactive/04_tangent.png")

  # the solver may have moved the points, so click where they actually are now
  let circleCenter = sketch.curves.filterIt(it.kind == ckCircle)[0].center
  win.clickAt(fixBtn)
  win.mouseClick(vec2(circleCenter.x.float32, circleCenter.y.float32))
  win.saveScreenshot("local_screenshots/v_solver_interactive/05_fixed.png")

  let lineEnd = sketch.curves.filterIt(it.kind == ckLine)[0].b
  win.clickAt(selectBtn)
  win.mouseDrag(vec2(lineEnd.x.float32, lineEnd.y.float32), vec2(1000, 300))
  win.saveScreenshot("local_screenshots/v_solver_interactive/06_dragged.png")

  # a point placed anywhere, then snapped onto the circle
  let circle = sketch.curves.filterIt(it.kind == ckCircle)[0]
  win.clickAt(pointBtn)
  win.mouseClick(vec2(300, 650))
  win.clickAt(onCurveBtn)
  win.mouseClick(vec2(300, 650))
  win.mouseClick(vec2(circle.center.x.float32, (circle.center.y + circle.radius).float32))
  win.saveScreenshot("local_screenshots/v_solver_interactive/07_on_curve.png")

  # two points merged into one
  win.clickAt(pointBtn)
  win.mouseClick(vec2(900, 600))
  win.clickAt(coincidentBtn)
  win.mouseClick(vec2(900, 600))
  win.mouseClick(vec2(960, 660))
  win.saveScreenshot("local_screenshots/v_solver_interactive/08_coincident.png")

  # a circular arc and an ellipse arc
  win.clickAt(arcBtn)
  win.mouseClick(vec2(1050, 120))
  win.mouseClick(vec2(1150, 120))
  win.mouseClick(vec2(1050, 220))

  win.clickAt(ellipseArcBtn)
  win.mouseClick(vec2(320, 320))
  win.mouseClick(vec2(410, 320))
  win.mouseClick(vec2(320, 380))
  win.saveScreenshot("local_screenshots/v_solver_interactive/09_arcs.png")

  # fixing the arcs paints them orange
  win.clickAt(fixBtn)
  win.mouseClick(vec2(1120, 190))
  win.mouseClick(vec2(384, 362))
  win.saveScreenshot("local_screenshots/v_solver_interactive/10_arcs_fixed.png")

  # unfixing the arc and dragging its end and the circle edge changes the radius
  win.mouseClick(vec2(1120, 190))
  win.clickAt(selectBtn)
  win.mouseDrag(vec2(1050, 220), vec2(1180, 260))
  win.mouseDrag(vec2(556, 648), vec2(556, 730))
  win.saveScreenshot("local_screenshots/v_solver_interactive/11_drag_radius.png")

  # incremental mode: trials are solved from the previous state
  win.clickAt(dragModeBtn)
  win.mouseDrag(vec2(556, 730), vec2(430, 700))
  win.saveScreenshot("local_screenshots/v_solver_interactive/12_incremental.png")

else:
  when defined(inspector): openInspector win
  run win