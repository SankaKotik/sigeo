import ../core/[vectors, points]
import ../macros/[interfaces]
export implementInterfaceFor


makeInterface Surface3:
  ## U,V -> X,Y,Z

  proc pointAt(this; uv: Point2): Point3

  proc tangentsAt(this; uv: Point2): tuple[u, v: V3]
    ## derivatives of `pointAt` by u and v

  proc closestPointTo(this; p: Point3, near: Point2): Point2
    ## uv of the surface point that is the closest to `p`.
    ## on periodic surfaces uv is ambiguous, the variant closest to `near` is returned

  proc signedDistanceTo(this; p: Point3): Float
    ## distance from `p` to the surface, negative on the inner side:
    ## behind a plane (opposite to `axisZ`), inside a cylinder, a sphere or a torus tube
  
  proc period(this; uv: Point2): V2
    ## change of uv that does not change the point of the surface, zero where the surface is not periodic.
    ## (the period of u of the sphere depends on v, it is zero at the poles)


proc toOwnedSurface3*(s: Surface3): OwnedSurface3 =
  assert s.obj != nil
  result.vtable = s.vtable
  s.vtable.dup(s.obj, result.obj)


proc normalAt*(surface: Surface3, uv: Point2): V3 =
  ## normal to the surface at `uv` as a cross product of its tangents, not normalized.
  ## for the cylinder, sphere and torus it points to the inner side
  let t = surface.tangentsAt(uv)
  t.u.cross(t.v)
