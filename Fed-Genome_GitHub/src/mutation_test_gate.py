# -*- coding: utf-8 -*-
"""Mutation testing for the Fed-Genome two-level gate.

verify_two_level_gate.py enumerates the finite certificate table and asserts
seven properties. Passing assertions prove nothing on their own: an assertion
that cannot fail is indistinguishable from one that holds. This script breaks
the gate rules on purpose, one mutation at a time, re-runs the same seven
property checks against each mutant, and reports which property kills it.

Each mutant is declared SEMANTIC or NEUTRAL before it is run. A NEUTRAL mutant
is a rewrite that changes the source text without changing the decision
function; it is expected to survive, and counting it as an escape would inflate
the kill ratio. Only SEMANTIC mutants that survive are findings.

    python mutation_test_gate.py
"""
from __future__ import annotations

from itertools import permutations, product

TRANSFER = "TRANSFER"
CANNOT_ASSESS = "CANNOT_ASSESS"
REJECT = "REJECT"
RETAIN = "RETAIN"
FLAG = "FLAG"
WITHHOLD = "WITHHOLD"

CERTIFICATES = list(product([False, True], repeat=4))
PROFILES = list(product([TRANSFER, CANNOT_ASSESS, REJECT], repeat=3))


# ---------------------------------------------------------------- original ----
def local_gate(present, estimable, concordant, significant):
    if not present or not estimable:
        return CANNOT_ASSESS
    if not concordant:
        return REJECT if significant else CANNOT_ASSESS
    return TRANSFER if significant else CANNOT_ASSESS


def shared_status(verdicts, threshold=2):
    reject_count = sum(v == REJECT for v in verdicts)
    if reject_count >= threshold:
        return WITHHOLD
    if reject_count:
        return FLAG
    return RETAIN


def local_admit(verdict):
    return verdict == TRANSFER


# ------------------------------------------------- the seven property checks ---
def properties(lg, ss):
    """The same seven checks verify_two_level_gate.py asserts."""
    out = {}
    ev = [(c, lg(*c)) for c in CERTIFICATES]

    out["deference"] = all(
        v != TRANSFER for (present, estimable, _, _), v in ev
        if not present or not estimable)
    out["safety"] = all(
        v != TRANSFER for (_, _, concordant, _), v in ev if not concordant)

    # Order invariance of the shared layer. This is what the manuscript means by
    # "Determinism is checked by permuting receiver order". The corresponding
    # An earlier version of verify_two_level_gate.py compared a value with
    # itself. Both scripts now use this receiver-order invariance check.
    out["determinism"] = all(
        len({ss(p) for p in set(permutations(prof))}) == 1 for prof in PROFILES)

    out["sovereignty_witness"] = (
        local_admit(TRANSFER) and not local_admit(REJECT)
        and ss((TRANSFER, REJECT, CANNOT_ASSESS)) == FLAG)
    out["shared_liveness"] = all(
        ss(p) != WITHHOLD for p in PROFILES if p.count(REJECT) < 2)
    out["withholding_threshold"] = all(
        ss(p) == WITHHOLD for p in PROFILES if p.count(REJECT) >= 2)
    out["conservative_extension"] = (
        ss((TRANSFER, TRANSFER, TRANSFER)) == RETAIN)
    return out


# -------------------------------------------------------------------- mutants --
MUTANTS = []


def mutant(name, kind, note):
    def deco(fn):
        MUTANTS.append((name, kind, note, fn))
        return fn
    return deco


# --- local gate -------------------------------------------------------------
@mutant("M1 local: deference guard removed", "SEMANTIC",
        "an absent or inestimable locus can reach TRANSFER")
def m1():
    def lg(present, estimable, concordant, significant):
        if not concordant:
            return REJECT if significant else CANNOT_ASSESS
        return TRANSFER if significant else CANNOT_ASSESS
    return lg, shared_status


@mutant("M2 local: concordance guard removed", "SEMANTIC",
        "a sign-discordant locus can reach TRANSFER")
def m2():
    def lg(present, estimable, concordant, significant):
        if not present or not estimable:
            return CANNOT_ASSESS
        return TRANSFER if significant else CANNOT_ASSESS
    return lg, shared_status


@mutant("M3 local: estimable dropped from the guard", "SEMANTIC",
        "present but not estimable can reach TRANSFER")
def m3():
    def lg(present, estimable, concordant, significant):
        if not present:
            return CANNOT_ASSESS
        if not concordant:
            return REJECT if significant else CANNOT_ASSESS
        return TRANSFER if significant else CANNOT_ASSESS
    return lg, shared_status


@mutant("M4 local: REJECT no longer needs significance", "SEMANTIC",
        "any discordant locus becomes REJECT instead of CANNOT_ASSESS")
def m4():
    def lg(present, estimable, concordant, significant):
        if not present or not estimable:
            return CANNOT_ASSESS
        if not concordant:
            return REJECT
        return TRANSFER if significant else CANNOT_ASSESS
    return lg, shared_status


@mutant("M5 local: TRANSFER no longer needs significance", "SEMANTIC",
        "a concordant but unconfirmed locus is admitted")
def m5():
    def lg(present, estimable, concordant, significant):
        if not present or not estimable:
            return CANNOT_ASSESS
        if not concordant:
            return REJECT if significant else CANNOT_ASSESS
        return TRANSFER
    return lg, shared_status


@mutant("M6 local: guard order swapped", "NEUTRAL",
        "not estimable or not present is the same predicate")
def m6():
    def lg(present, estimable, concordant, significant):
        if not estimable or not present:
            return CANNOT_ASSESS
        if not concordant:
            return REJECT if significant else CANNOT_ASSESS
        return TRANSFER if significant else CANNOT_ASSESS
    return lg, shared_status


# --- shared layer -----------------------------------------------------------
@mutant("M7 shared: withhold threshold 2 -> 1", "SEMANTIC",
        "one rejection withholds for everyone")
def m7():
    return local_gate, (lambda v, threshold=1: shared_status(v, 1))


@mutant("M8 shared: withhold threshold 2 -> 3", "SEMANTIC",
        "two matching rejections no longer withhold")
def m8():
    return local_gate, (lambda v, threshold=3: shared_status(v, 3))


@mutant("M9 shared: CANNOT_ASSESS counts toward m", "SEMANTIC",
        "absent evidence is treated as a rejection")
def m9():
    def ss(verdicts, threshold=2):
        n = sum(v in (REJECT, CANNOT_ASSESS) for v in verdicts)
        if n >= threshold:
            return WITHHOLD
        if n:
            return FLAG
        return RETAIN
    return local_gate, ss


@mutant("M10 shared: all-TRANSFER returns FLAG", "SEMANTIC",
        "the gate is no longer a conservative extension")
def m10():
    def ss(verdicts, threshold=2):
        if sum(v == REJECT for v in verdicts) >= threshold:
            return WITHHOLD
        return FLAG
    return local_gate, ss


@mutant("M11 shared: decision depends on receiver order", "SEMANTIC",
        "withholds only when the first two receivers reject")
def m11():
    def ss(verdicts, threshold=2):
        if verdicts[0] == REJECT and verdicts[1] == REJECT:
            return WITHHOLD
        if any(v == REJECT for v in verdicts):
            return FLAG
        return RETAIN
    return local_gate, ss


@mutant("M12 shared: >= 2 rewritten as > 1", "NEUTRAL",
        "same predicate on integers")
def m12():
    def ss(verdicts, threshold=2):
        n = sum(v == REJECT for v in verdicts)
        if n > threshold - 1:
            return WITHHOLD
        if n:
            return FLAG
        return RETAIN
    return local_gate, ss


# ------------------------------------------------------------------- report ---
def main():
    base = properties(local_gate, shared_status)
    assert all(base.values()), "the unmutated gate must pass every check first"
    print("baseline: all %d properties hold on the unmutated gate" % len(base))
    print("checked %d certificate states and %d receiver profiles per mutant"
          % (len(CERTIFICATES), len(PROFILES)))
    print()

    rows = []
    for name, kind, note, build in MUTANTS:
        lg, ss = build()
        res = properties(lg, ss)
        killed_by = [k for k, ok in res.items() if not ok]
        rows.append((name, kind, note, killed_by))

    width = max(len(r[0]) for r in rows)
    for name, kind, note, killed_by in rows:
        verdict = "KILLED" if killed_by else "SURVIVED"
        print("%-*s  %-8s  %s" % (width, name, kind, verdict))
        if killed_by:
            print("%-*s      killed by: %s" % (width, "", ", ".join(killed_by)))
        else:
            print("%-*s      no property fails: %s" % (width, "", note))

    sem = [r for r in rows if r[1] == "SEMANTIC"]
    neu = [r for r in rows if r[1] == "NEUTRAL"]
    sem_killed = [r for r in sem if r[3]]
    neu_killed = [r for r in neu if r[3]]

    print()
    print("semantic mutants : %d, killed %d, survived %d  (kill ratio %.2f)"
          % (len(sem), len(sem_killed), len(sem) - len(sem_killed),
             len(sem_killed) / len(sem)))
    print("neutral mutants  : %d, killed %d (must be 0), survived %d"
          % (len(neu), len(neu_killed), len(neu) - len(neu_killed)))
    assert not neu_killed, "a neutral rewrite was killed; a check is too strict"

    escapes = [r for r in sem if not r[3]]
    if escapes:
        print()
        print("SEMANTIC ESCAPES -- the property set does not constrain these:")
        for name, _, note, _ in escapes:
            print("  %s" % name)
            print("      %s" % note)


if __name__ == "__main__":
    main()
