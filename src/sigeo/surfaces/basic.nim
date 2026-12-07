import std/[math]
import ../core/[vectors, points, placement]
import ./isurface3

type
  Plane3* = Placement

  CylinderSurface3* = object
    center*: Point3
    axisX*, axisY*, axisZ*: NormalVec3
    radius*: Float

  SphereSurface3* = object
    center*: Point3
    axisX*, axisY*, axisZ*: NormalVec3
    radius*: Float

  ThorusSurface3* = object
    center*: Point3
    axisX*, axisY*, axisZ*: NormalVec3
    innerRadius*, outerRadius*: Float
      ## innerRadius is the radius of the tube, outerRadius is the distance from the center to the middle of the tube
  
  # todo: ConeSurface3


proc pointAt*(surface: Plane3, uv: Point2): Point3 =
  surface.pos + uv.x * surface.axisX + uv.y * surface.axisY

proc pointAt*(surface: CylinderSurface3, uv: Point2): Point3 =
  surface.center +
  sin(uv.x / surface.radius) * surface.radius * surface.axisX +
  cos(uv.x / surface.radius) * surface.radius * surface.axisY +
  uv.y * surface.axisZ

proc pointAt*(surface: SphereSurface3, uv: Point2): Point3 =
  let ringRadius = surface.radius * cos(uv.y / surface.radius)
  if ringRadius == 0:  # a pole, uv.x means nothing there
    return surface.center + sin(uv.y / surface.radius) * surface.radius * surface.axisZ
  surface.center +
  sin(uv.x / ringRadius) * ringRadius * surface.axisX +
  cos(uv.x / ringRadius) * ringRadius * surface.axisY +
  sin(uv.y / surface.radius) * surface.radius * surface.axisZ

proc pointAt*(surface: ThorusSurface3, uv: Point2): Point3 =
  let sinX = sin(uv.x / surface.outerRadius)
  let cosX = cos(uv.x / surface.outerRadius)
  let center =
    surface.center +
    sinX * surface.outerRadius * surface.axisX +
    cosX * surface.outerRadius * surface.axisY
  let innerAxisX = sinX * surface.axisX + cosX * surface.axisY
  center +
  cos(uv.y / surface.innerRadius) * surface.innerRadius * innerAxisX +
  sin(uv.y / surface.innerRadius) * surface.innerRadius * surface.axisZ


proc tangentsAt*(surface: Plane3, uv: Point2): tuple[u, v: V3] =
  (surface.axisX.V3, surface.axisY.V3)

proc tangentsAt*(surface: CylinderSurface3, uv: Point2): tuple[u, v: V3] =
  (
    cos(uv.x / surface.radius) * surface.axisX.V3 - sin(uv.x / surface.radius) * surface.axisY.V3,
    surface.axisZ.V3,
  )

proc tangentsAt*(surface: SphereSurface3, uv: Point2): tuple[u, v: V3] =
  let
    latitude = uv.y / surface.radius
    ringRadius = surface.radius * cos(latitude)
  if ringRadius == 0:  # a pole, uv.x means nothing there
    return (v3(0), -sin(latitude) * surface.axisY.V3 + cos(latitude) * surface.axisZ.V3)
  let
    longitude = uv.x / ringRadius
    sinLongitude = sin(longitude)
    cosLongitude = cos(longitude)
    ringRadiusDer = -sin(latitude)  # by v. u is the arc length along the ring, so the longitude changes with it too
  (
    cosLongitude * surface.axisX.V3 - sinLongitude * surface.axisY.V3,
    ringRadiusDer * ((sinLongitude - longitude * cosLongitude) * surface.axisX.V3 +
      (cosLongitude + longitude * sinLongitude) * surface.axisY.V3) +
      cos(latitude) * surface.axisZ.V3,
  )

proc tangentsAt*(surface: ThorusSurface3, uv: Point2): tuple[u, v: V3] =
  let
    sinX = sin(uv.x / surface.outerRadius)
    cosX = cos(uv.x / surface.outerRadius)
    sinY = sin(uv.y / surface.innerRadius)
    cosY = cos(uv.y / surface.innerRadius)
  (
    (1 + cosY * surface.innerRadius / surface.outerRadius) * (cosX * surface.axisX.V3 - sinX * surface.axisY.V3),
    -sinY * (sinX * surface.axisX.V3 + cosX * surface.axisY.V3) + cosY * surface.axisZ.V3,
  )


proc closestPointTo*(surface: Plane3, p: Point3, near: Point2): Point2 =
  let d = p - surface.pos
  point2(d.lenOnAxis(surface.axisX), d.lenOnAxis(surface.axisY))

proc closestPointTo*(surface: CylinderSurface3, p: Point3, near: Point2): Point2 =
  let d = p - surface.center
  var u = arctan2(d.lenOnAxis(surface.axisX), d.lenOnAxis(surface.axisY)) * surface.radius
  u = near.x + normalizeAngle((u - near.x) / surface.radius) * surface.radius
  point2(u, d.lenOnAxis(surface.axisZ))

proc closestPointTo*(surface: SphereSurface3, p: Point3, near: Point2): Point2 =
  let d = p - surface.center
  let
    latitude = arctan2(d.lenOnAxis(surface.axisZ), hypot(d.lenOnAxis(surface.axisX), d.lenOnAxis(surface.axisY)))
    ringRadius = surface.radius * cos(latitude)
  var u = 0.Float
  if ringRadius != 0:
    u = arctan2(d.lenOnAxis(surface.axisX), d.lenOnAxis(surface.axisY)) * ringRadius
    u = near.x + normalizeAngle((u - near.x) / ringRadius) * ringRadius
  point2(u, latitude * surface.radius)

proc closestPointTo*(surface: ThorusSurface3, p: Point3, near: Point2): Point2 =
  let
    d = p - surface.center
    rho = hypot(d.lenOnAxis(surface.axisX), d.lenOnAxis(surface.axisY))
  var
    u = arctan2(d.lenOnAxis(surface.axisX), d.lenOnAxis(surface.axisY)) * surface.outerRadius
    v = arctan2(d.lenOnAxis(surface.axisZ), rho - surface.outerRadius) * surface.innerRadius
  u = near.x + normalizeAngle((u - near.x) / surface.outerRadius) * surface.outerRadius
  v = near.y + normalizeAngle((v - near.y) / surface.innerRadius) * surface.innerRadius
  point2(u, v)


proc signedDistanceTo*(surface: Plane3, p: Point3): Float =
  (p - surface.pos).lenOnAxis(surface.axisZ)

proc signedDistanceTo*(surface: CylinderSurface3, p: Point3): Float =
  let d = p - surface.center
  hypot(d.lenOnAxis(surface.axisX), d.lenOnAxis(surface.axisY)) - surface.radius

proc signedDistanceTo*(surface: SphereSurface3, p: Point3): Float =
  (p - surface.center).length - surface.radius

proc signedDistanceTo*(surface: ThorusSurface3, p: Point3): Float =
  let d = p - surface.center
  hypot(hypot(d.lenOnAxis(surface.axisX), d.lenOnAxis(surface.axisY)) - surface.outerRadius, d.lenOnAxis(surface.axisZ)) - surface.innerRadius
  

proc period*(surface: Plane3, uv: Point2): V2 =
  v2(0, 0)

proc period*(surface: CylinderSurface3, uv: Point2): V2 =
  v2(2 * Pi * surface.radius, 0)

proc period*(surface: SphereSurface3, uv: Point2): V2 =
  let r = surface.radius
  v2(2 * Pi * r * cos(uv.y / r), 0)

proc period*(surface: ThorusSurface3, uv: Point2): V2 =
  v2(2 * Pi * surface.outerRadius, 2 * Pi * surface.innerRadius)

  
Surface3.implementInterfaceFor(Plane3)
Surface3.implementInterfaceFor(CylinderSurface3)
Surface3.implementInterfaceFor(SphereSurface3)
Surface3.implementInterfaceFor(ThorusSurface3)
