"""Finite N13 gate; structural checking is not scientific certification."""
COUNTS=(4,4,5,4,4,4,4,4,4,5,5,4,4,4)
EXPECTED=tuple(f"AC-N{i:02d}-{j:02d}" for i,n in enumerate(COUNTS) for j in range(1,n+1))
assert len(EXPECTED)==59
def decide(rows,claims):
    ids=[x.get("id") for x in rows]
    if len(ids)!=len(EXPECTED) or set(ids)!=set(EXPECTED):return "BLOCKED"
    if not all(x.get("mandatory") is True and x.get("evidence_verified") is True and x.get("status")=="PASS_SCOPED" for x in rows):return "BLOCKED"
    if set(claims)!={"smooth","rapid","slow"} or not all(v is True for v in claims.values()):return "BLOCKED"
    return "PRODUCTION_READY_SCOPED"
