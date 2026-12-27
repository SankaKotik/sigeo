# sigeo

Computational geometry

![example](examples/example.png)

(work-in-progress, do not use)


## Example

[extrusion, shown on window](examples/extrusion.nim)

```nim
proc spiralF(t: float): Point3 = point3(cos(t / 50) * 2, t / 100, sin(t / 50) * 2)

let spiral = Curve3d(
  speedAtParam: proc(t: FloatParam): Float =
    1 / 20
  ,
  pointAtParam: proc(t: FloatParam): Point3 =
    spiralF(t * 1000)
  ,
  derAtParam: proc(t: FloatParam): NormalVec3 =
    let u = t * 20
    vec3(-sin(u) * 40, 10, cos(u) * 40).normal
  ,
  xAxisAtParam: proc(t: FloatParam): NormalVec3 =
    let u = t * 20
    vec3(cos(u), 0, sin(u)).normal
  ,
)

let circle = circleArc(point2(), 1/2)


let grid = extrusionShellGrid(
  contour = circle,
  spine = spiral,
  # sag = 0.1,
)
```

![shaft](examples/shaft.png)
[shaft, shown on window](examples/shaft.nim)


## SDF

`sigeo/sdf` provides a signed distance field (SDF) core based on
[Inigo Quilez's article "Distance functions"](https://iquilezles.org/articles/distfunctions/):
primitives (`sdSphere`, `sdBox`, `sdTorus`, `sdCappedCone`, ...), operators
(`opUnion`, `opSmoothUnion`, `opSubtraction`, `opElongate`, `opRound`, `opOnion`,
`opTwist`, `opRepetition`, ...), and a translation of an SDF world into polygons
(`polygonize`, marching tetrahedra producing a watertight `Grid3`).

```nim
import sigeo/[core, sdf]

let shape = sdSphere(p3(0, 0, 0), 1)
  .opUnion(sdBox(p3(1.5, 0, 0), v3(1, 0.5, 0.5)))
  .opSmoothUnion(sdSphere(p3(1.5, 1.5, 0), 0.6), 0.3)
  .opRound(0.05)

let mesh: Grid3 = shape.polygonize(step = 0.05)
```

Every `Sdf3` tracks conservative bounds, so `polygonize` can detect the sampling
area automatically; unbounded shapes (planes, infinite repetition, space
deformations like `opTwist`) require explicit bounds:

```nim
let twisted = sdBox(p3(0, 1, 0), v3(0.85, 0.3, 0.3)).opTwist(2.2)
let mesh = twisted.polygonize(bounds3(p3(-1.6, 0, -1.6), p3(1.6, 2, 1.6)), step = 0.025)
```

### Optimizing an SDF

Every operator records itself in a syntax tree (`SdfAst`), so a shape is a tree of
operators with primitives as leaves. `optimize` (alias `.optimized`) simplifies the
tree and compiles it back into a single distance function that returns the same
values (up to the rounding of the bounds checks):

- nested unions, intersections and subtractions are flattened, `a ∪ a` is `a`,
  `a ∪ (a − b)` is `a`, `a ∩ (a ∪ b)` is `a`, `a xor a` and `a − a` are empty shapes;
- operators that change nothing are removed (translation by zero, scaling by one,
  rotation by zero angle), two mirrors across the same plane cancel out and mirrors
  across different planes are merged;
- smooth operations with a non-positive transition size become plain ones;
- `opXor` evaluates each of its operands once instead of twice;
- sines and cosines of rotations are computed once, not on every call, and a primitive
  that is an operand of an operator is called directly, without the closure of the
  operator in between;
- in unions and subtractions a shape is not evaluated when the point is too far from
  its bounds to affect the result, and many shapes are grouped into a hierarchy of
  bounding boxes. A shape is tested only when skipping it saves more than the test
  costs: two spheres are faster to evaluate than to test, a hundred of them are not.

```nim
let fast = shape.optimized
let mesh: Grid3 = fast.polygonize(step = 0.05)

var info: SdfOptInfo
discard shape.optimize(info)   # nodes, sharedNodes, prunableNodes, clusters
echo fast.ast                  # the tree, `*` marks the shapes that can be skipped
```

Shapes whose function can return less than the distance to their own bounds are
never skipped: primitives marked `lowerBound` (`sdEllipsoid`, `sdTriPrism`, ...),
shapes shrunk with a negative `opRound`, and intersections whose bounds are smaller
than the bounds of every operand (a shape cut by a plane has the bounds of the shape
and is skipped like the shape). Unbounded shapes (`opRepetition`, `opTwist`, ...)
are never skipped either.

### Manifold Dual Contouring

`polygonizeDC` is an alternative polygonizer built on a sparse octree
([Dual Contouring of Hermite Data](https://www.cs.rice.edu/~jwarren/papers/dualcontour.pdf),
Ju/Zhou/Hu 2002; [Manifold Dual Contouring](https://people.engr.tamu.edu/schaefer/research/dualsimp_tvcg.pdf),
Schaefer/Ju/Warren 2007). Compared to `polygonize` it:

- adapts the octree to the shape: flat regions are covered by a few large cells
  (at most `4 * step` wide), curved and sharp regions are refined down to `step`,
  so the same `step` produces far fewer triangles;
- preserves sharp features (box corners and edges) almost exactly by placing one
  vertex per surface cell at the minimizer of a quadratic error function over
  the crossing points and normals (`sharpFeatures`, on by default), including
  the ones that do not align with the lattice (rotated boxes, twisted shapes);
- outputs closed manifold meshes: cells that cannot be described by a single
  surface sheet are subdivided past `step` (down to `step / 8`), and every
  vertex stays inside its cell.

```nim
let mesh: Grid3 = shape.polygonizeDC(step = 0.05)
```

`errorFactor` (default `0.05`) controls the curvature-driven refinement: larger
values produce coarser meshes, `0` disables curvature refinement.

The surface is located by the sign changes of the field, so features thinner
than `step / 8` (thin sheets, needle tips, the material wedge next to a shallow
concave crease) cannot be seen; there the mesh may contain a few non-manifold
pinch points, but it stays closed. Operators breaking the distance field
(`opTwist`, `opCheapBend`, `opDisplace`) work as well, with explicit `bounds`.

2D SDFs (`Sdf2`) can be extruded and revolved into 3D: `sdCircle(...).opExtrusion(0.5)`,
`sdCircle(...).opRevolution(1.0)`.

There is also a full set of exact 2D primitives from Inigo Quilez's article
["2D distance functions"](https://iquilezles.org/articles/distfunctions2d/):
`sdRoundedBox`, `sdChamferBox`, `sdOrientedBox`, `sdRhombus`, `sdTrapezoid`,
`sdParallelogram`, `sdTriangle`/`sdTriangleIsosceles`/`sdEquilateralTriangle`,
`sdUnevenCapsule`, `sdPentagon`/`sdHexagon`/`sdOctogon`, `sdHexagram`/`sdPentagram`/`sdStar`,
`sdPie`, `sdCutDisk`, `sdArc`, `sdRing`, `sdHorseshoe`, `sdVesica`/`sdOrientedVesica`,
`sdMoon`, `sdRoundedCross`, `sdCross`, `sdRoundedX`, `sdEgg`, `sdHeart`, `sdEllipse`,
plus sketches made of polylines: `sdPolygon` (a signed closed contour) and
`sdPolyline` (an unsigned wire). The 2D operators (`opUnion`, `opSmoothUnion`,
`opSubtraction`, `opRound`, `opOnion`, `opTranslate`, `opRotate`, `opSymX`, ...)
mirror the 3D ones, so a typical 2D-to-3D workflow looks like:

```nim
let sketch = sdPolygon([p2(-1, -1), p2(1, -1), p2(1, 1), p2(-1, 1)])
  .opSubtraction(sdCircle(p2(0, 0), 0.5))
let plate = sketch.opExtrusion(0.5)
let mesh: Grid3 = plate.polygonize(step = 0.05)
```


## Compile flags

- Float size:  
  Which float type to use by default in sigeo, also applied as float type for vectors, points and matrices.
  - `-d:sigeo_use_float64` (default) - Float = float64
  - `-d:sigeo_use_float32` - Float = float32

- Zero-sized vector normalization:  
  What to do if trying to normalize zero-sized normal vector.
  - `-d:sigeo_raise_valueError_when_zeroLen_normal_vector` (default) - raise an error
  - `-d:sigeo_assume_no_zeroLen_normal_vector` - undefined behaviour
  - `-d:sigeo_return_axisX_when_zeroLen_normal_vector` - return vec2(1, 0) | vec3(1, 0, 0)

- Zero-sized curves:  
  What to do if trying to create zero-sized curve.
  - `-d:sigeo_raise_exception_when_costructed_curve_has_zero_length` (default) - raise exception
  - `-d:sigeo_return_small_curve_when_costructed_curve_has_zero_length` - create a very small curve

