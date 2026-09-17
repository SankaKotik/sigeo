import ./expressions

type
  EquationSystem* = ref object
    equations*: seq[Expression]
    unknowns*: seq[ptr float32]

