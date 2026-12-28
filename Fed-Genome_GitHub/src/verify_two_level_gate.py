"""Exhaustive checks for the Fed-Genome two-level gate.

The script verifies the finite certificate-to-verdict map and the separation
between receiver-local admission and federation-level withholding. It does not
verify that biological certificates are true or that cohorts are independent.
"""

from itertools import permutations, product


TRANSFER = "TRANSFER"
CANNOT_ASSESS = "CANNOT_ASSESS"
REJECT = "REJECT"
RETAIN = "RETAIN"
FLAG = "FLAG"
WITHHOLD = "WITHHOLD"


def local_gate(present: bool, estimable: bool, concordant: bool, significant: bool) -> str:
    if not present or not estimable:
        return CANNOT_ASSESS
    if not concordant:
        return REJECT if significant else CANNOT_ASSESS
    return TRANSFER if significant else CANNOT_ASSESS


def local_admit(verdict: str) -> bool:
    return verdict == TRANSFER


def shared_status(verdicts: tuple[str, ...], threshold: int = 2) -> str:
    reject_count = sum(v == REJECT for v in verdicts)
    if reject_count >= threshold:
        return WITHHOLD
    if reject_count:
        return FLAG
    return RETAIN


certificates = list(product([False, True], repeat=4))
evaluated = [(c, local_gate(*c)) for c in certificates]

assert all(v != TRANSFER for (present, estimable, _, _), v in evaluated
           if not present or not estimable), "Deference failed"
assert all(v != TRANSFER for (_, _, concordant, _), v in evaluated
           if not concordant), "Safety failed"
profiles = list(product([TRANSFER, CANNOT_ASSESS, REJECT], repeat=3))
assert all(shared_status(p) == shared_status(q)
           for p in profiles for q in set(permutations(p))), \
    "Determinism failed"
assert all(shared_status(p) != WITHHOLD for p in profiles if p.count(REJECT) < 2), \
    "Shared liveness failed"
assert all(shared_status(p) == WITHHOLD for p in profiles if p.count(REJECT) >= 2), \
    "Withholding threshold failed"
assert shared_status((TRANSFER, TRANSFER, TRANSFER)) == RETAIN, \
    "Conservative extension failed"

# Constructive authority-separation witness: CSA refuses locally, EAS admits,
# and one rejection only flags shared state.
witness = (TRANSFER, REJECT, CANNOT_ASSESS)
assert local_admit(witness[0]) and not local_admit(witness[1]), \
    "Receiver sovereignty failed"
assert shared_status(witness) == FLAG, "Authority separation failed"

print("PASS: deference")
print("PASS: safety")
print("PASS: determinism")
print("PASS: receiver sovereignty witness")
print("PASS: shared liveness")
print("PASS: withholding threshold")
print("PASS: conservative extension")
print(f"Checked {len(certificates)} certificate states and {len(profiles)} receiver profiles.")
