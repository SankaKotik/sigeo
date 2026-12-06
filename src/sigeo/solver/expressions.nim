import std/[math]

type
  ExpressionKind* = enum
    UndefinedE  # NaN
    LitE        # 1
    TermE       # x
    UnaryE      # +x
    BinaryE     # a + b

  UnaryOp* = enum
    `+x`
    `-x`
    `x^2`
    `sqrt(x)`
    `abs(x)`
    `norm(x)`
    `sign(x)`
    
  BinaryOp* = enum
    `a+b`
    `a-b`
    `a*b`
    `a/b`
    
    # `a^b`
    # `max(a,b)`
    # `min(a,b)`

    `a=b`
    `a<b`
    `a<=b`
    `a>b`
    `a>=b`
  
  Expression* {.acyclic.} = ref object
    case kind*: ExpressionKind
    of UndefinedE: discard
    of LitE:
      l*: float32
    of TermE:
      t*: ptr float32
    of UnaryE:
      u*: tuple[x: Expression, op: UnaryOp]
    of BinaryE:
      b*: tuple[a, b: Expression, op: BinaryOp]


proc lit*(l: float32): Expression {.inline.} = Expression(kind: LitE, l: l)
proc term*(t: ptr float32): Expression {.inline.} = Expression(kind: TermE, t: t)
proc `[]`*(op: UnaryOp, a: Expression): Expression {.inline.} = Expression(kind: UnaryE, u: (a, op))
proc `[]`*(op: BinaryOp, a, b: Expression): Expression {.inline.} = Expression(kind: BinaryE, b: (a, b, op))

let undefined* = Expression()
let zero* = lit 0
let one* = lit 1
let two* = lit 2


proc `==`*(x: Expression, k: ExpressionKind): bool {.inline.} = x.kind == k
proc `==`*(a: Expression, k: UnaryOp): bool {.inline.} = a.kind == UnaryE and a.u.op == k
proc `==`*(a: Expression, k: BinaryOp): bool {.inline.} = a.kind == BinaryE and a.b.op == k
proc `===`*(x: Expression, l: float32): bool {.inline.} = x.kind == LitE and x.l == l


proc `-`*(x: Expression): Expression =
  if x === 0: x
  elif x == LitE: lit(-x.l)
  elif x == `-x`: x.u.x
  else: `-x`[x]

proc sqr*(x: Expression): Expression =
  if x === 0 or x === 1: x
  elif x == LitE: lit(x.l * x.l)
  elif x == `sqrt(x)`: x.u.x
  else: `x^2`[x]

proc sqrt*(x: Expression): Expression =
  if x === 0 or x === 1: x
  elif x == LitE: lit(sqrt(x.l))
  elif x == `x^2`: x.u.x
  else: `sqrt(x)`[x]

proc abs*(x: Expression): Expression =
  if x == LitE and x.l >= 0: x
  elif x == LitE: lit(abs(x.l))
  else: `abs(x)`[x]

proc norm*(x: Expression): Expression {.inline.} =
  `norm(x)`[x]

proc sign*(x: Expression): Expression {.inline.} =
  `sign(x)`[x]


proc `+`*(a, b: Expression): Expression =
  if a === 0: b
  elif b === 0: a
  elif a == LitE and b == LitE: lit(a.l + b.l)
  else: `a+b`[a, b]

proc `-`*(a, b: Expression): Expression =
  if a === 0: -b
  elif b === 0: a
  elif a == LitE and b == LitE: lit(a.l - b.l)
  else: `a-b`[a, b]

proc `*`*(a, b: Expression): Expression =
  if a === 0 or b === 0: lit(0)
  elif a === 1: b
  elif b === 1: a
  elif a === -1: -b
  elif b === -1: -a
  elif a == LitE and b == LitE: lit(a.l * b.l)
  else: `a*b`[a, b]

proc `/`*(a, b: Expression): Expression =
  if a === 0: lit(0)
  # elif b === 0: undefined
  # elif a === 1: b
  elif b === 1: a
  # elif a === -1: -b
  elif b === -1: -a
  # elif a.kind == LitE and b.kind == LitE: lit(a.l / b.l)
  else: `a/b`[a, b]


proc `$`*(e: Expression): string =
  case e.kind
  of UndefinedE:
    return "NaN"

  of LitE:
    return $e.l
  
  of TermE:
    return "@(" & $e.t[] & ")"
  
  of UnaryE:
    let x = $e.u.x
    return case e.u.op
    of `+x`: "+(" & x & ")"
    of `-x`: "-(" & x & ")"
    of `x^2`: "(" & x & ")^2"
    of `sqrt(x)`: "sqrt(" & x & ")"
    of `abs(x)`: "abs(" & x & ")"
    of `norm(x)`: "norm(" & x & ")"
    of `sign(x)`: "sign(" & x & ")"
  
  of BinaryE:
    let a = $e.b.a
    let b = $e.b.b
    return case e.b.op
    of `a+b`: "(" & a & " + " & b & ")"
    of `a-b`: "(" & a & " - " & b & ")"
    of `a*b`: "(" & a & " * " & b & ")"
    of `a/b`: "(" & a & " / " & b & ")"
    # of `a^b`: "pow(" & a & ", " & b & ")"
    # of `max(a,b)`: "max(" & a & ", " & b & ")"
    # of `min(a,b)`: "min(" & a & ", " & b & ")"
    of `a=b`: a & " = " & b
    of `a<b`: a & " < " & b
    of `a<=b`: a & " <= " & b
    of `a>b`: a & " > " & b
    of `a>=b`: a & " >= " & b


proc eval*(e: Expression, scale: var float32): float32 =
  ## value of the expression, `scale` is set to the magnitude of the terms the value is computed from
  ## i.e. rounding makes the value inaccurate up to about `scale * epsilon(float32)`
  case e.kind
  of UndefinedE:
    scale = NaN
    result = NaN

  of LitE:
    scale = 0
    result = e.l
  
  of TermE:
    scale = abs(e.t[])
    result = e.t[]
  
  of UnaryE:
    let x = e.u.x.eval(scale)
    result = case e.u.op
    of `+x`: x
    of `-x`: -x
    of `x^2`: x * x
    of `sqrt(x)`: sqrt(x)
    of `abs(x)`: abs(x)
    of `norm(x)`: x
    of `sign(x)`: (if x >= 0: 1 else: -1)
    case e.u.op
    of `x^2`: scale = 2 * abs(x) * scale + abs(result)
    of `sqrt(x)`: scale = (if result > 0: scale / (2 * result) else: 0) + abs(result)
    of `sign(x)`: scale = 0
    else: discard
  
  of BinaryE:
    var
      scaleA: float32
      scaleB: float32
    let
      a = e.b.a.eval(scaleA)
      b = e.b.b.eval(scaleB)
    result = case e.b.op
    of `a+b`: a + b
    of `a-b`: a - b
    of `a*b`: a * b
    of `a/b`: a / b
    # of `a^b`: pow(a, b)
    # of `max(a,b)`: max(a, b)
    # of `min(a,b)`: min(a, b)
    of `a=b`: a - b
    of `a<b`, `a<=b`: abs(a - b) - (b - a)   # if b > a: 2*(b - a) else: 0
    of `a>b`, `a>=b`: abs(a - b) - (a - b)   # if a > b: -2*(a - b) else: 0
    case e.b.op
    of `a*b`: scale = abs(a) * scaleB + abs(b) * scaleA + abs(result)
    of `a/b`: scale = scaleA / abs(b) + abs(a) * scaleB / (b * b) + abs(result)
    of `a<b`, `a<=b`, `a>b`, `a>=b`: scale = 2 * (scaleA + scaleB + abs(a - b)) + abs(result)
    else: scale = scaleA + scaleB + abs(result)


proc eval*(e: Expression): float32 {.inline.} =
  var scale: float32
  e.eval(scale)


proc der*(e: Expression, p: ptr float32): Expression =
  case e.kind
  of UndefinedE:
    return undefined

  of LitE:
    return zero
  
  of TermE:
    return if e.t == p: one else: zero
  
  of UnaryE:
    let x = e.u.x
    let dx = x.der(p)

    return case e.u.op
    of `+x`: dx
    of `-x`: -dx
    of `x^2`: dx * two * x
    of `sqrt(x)`: dx / (two * sqrt(x))
    of `abs(x)`: dx * sign(x)
    of `norm(x)`: sign(x) * dx
    of `sign(x)`: zero
  
  of BinaryE:
    let a = e.b.a
    let b = e.b.b
    
    case e.b.op
    of `a<b`, `a<=b`: return (abs(a - b) - norm(b - a)).der(p)
    of `a>b`, `a>=b`: return (abs(a - b) - norm(a - b)).der(p)
    else: discard

    let da = a.der(p)
    let db = b.der(p)

    return case e.b.op
    of `a+b`: da + db
    of `a-b`: da - db
    of `a*b`: da * b + db * a
    of `a/b`: (da * b - db * a) / sqr(b)
    # of `a^b`: pow(a, b)
    # of `max(a,b)`: max(a, b)
    # of `min(a,b)`: min(a, b)
    of `a=b`: da - db
    of `a<b`, `a<=b`, `a>b`, `a>=b`: raise Defect.newException("unreachable")


proc clone*(e: Expression): Expression =
  case e.kind
  of UndefinedE: Expression()
  of LitE: lit(e.l)
  of TermE: term(e.t)
  of UnaryE: e.u.op[clone(e.u.x)]
  of BinaryE: e.b.op[clone(e.b.a), clone(e.b.b)]


proc substitude*(e: Expression, param: ptr float32, val: Expression) =
  case e.kind
  of UndefinedE: discard
  of LitE: discard
  of TermE:
    if e.t == param:
      e[] = val[]
  of UnaryE:
    e.u.x.substitude(param, val)
  of BinaryE:
    e.b.a.substitude(param, val)
    e.b.b.substitude(param, val)


proc reduceParams*(e: Expression, knowns: openArray[ptr float32]) =
  case e.kind
  of UndefinedE: discard
  of LitE: discard
  of TermE:
    if e.t in knowns:
      e[] = lit(e.t[])[]
  of UnaryE:
    e.u.x.reduceParams(knowns)
    if e.u.x == LitE:
      e[] = lit(e.eval)[]
  of BinaryE:
    e.b.a.reduceParams(knowns)
    e.b.b.reduceParams(knowns)
    if e.b.a == LitE and e.b.b == LitE:
      e[] = lit(e.eval)[]



when isMainModule:
  var x = 5'f32
  
  let e = term(x.addr).sqr + lit(2)
  echo "e = ", e.eval

  let dr = e.der(x.addr)
  echo "e.der(x): ", dr
  echo "e.der(x) = ", dr.eval
  
  e.substitude(x.addr, lit(3))
  echo "e.substitude(x, 3): ", e
  e.reduceParams([])
  echo "e.substitude(x, 3).reduceParams(): ", e


