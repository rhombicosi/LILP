"""Complete MIP start for the full LILP model (review of the warm-start PR, 30.11.2026).

The start structure (dot-bracket, from the .sol file of the simplified model or from a
prediction file) is parsed with forgi into its structural elements, and every element is
mapped to the variables of the full model (names as in lilp.py and the loop classes):

    base pairs                  P_i_j
    stacked pairs (stems)       STEM_i_j_(i+1)_(j-1)
    hairpins                    HAIRPIN_i_j               (closing pair)
    internal loops, bulges      INTERNAL_i_j_k_l, BULGE_i_j_k_l   (outer pair, inner pair)
    multiloops, exterior loop   BRANCH_a_b_c_d   neighbouring helices (a,b), (c,d) of one loop
                                                 with only unpaired nucleotides between them
                                BP_i_j           helix that is in such a BRANCH
                                CBRANCH_i_j_k_l  closing pair of a multiloop + its last helix
    unpaired nucleotides        X_i, Y_i, Z_i
    unpaired subsequences       SSQ_s_e          no pair inside (s, e)

Every other variable of the model gets 0, so the start is complete: Gurobi only checks it
instead of completing it with a sub-MIP. A loop variable is 1 exactly when its loop is in the
structure; this is the assignment the constraints force (if-then, loop energy > 0) or the
minimisation chooses (only-if, energy <= 0). A structure that breaks a limit of the model
(e.g. a hairpin over 12 nt, more than 15 unpaired nucleotides in a row) has no feasible
complete start: check() finds the violated constraints before the optimization.
"""
import re

import numpy as np
import forgi.graph.bulge_graph as fgb

SSQ = re.compile(r'^SSQ_(\d+)_(\d+)$')
TOLERANCE = 1e-6


def elements(dot_bracket):
    """forgi elements of a nested structure, as base pairs (1-based positions)."""
    bg = fgb.BulgeGraph.from_dotbracket(dot_bracket)
    d = bg.defines
    pairs, stacks = [], []
    for s in bg.stem_iterator():
        i1, i2, j1, j2 = d[s]
        helix = [(i1 + k, j2 - k) for k in range(i2 - i1 + 1)]
        pairs += helix
        stacks += list(zip(helix, helix[1:]))
    partner = {}
    for i, j in pairs:
        partner[i], partner[j] = j, i

    hairpins = []
    for h in bg.hloop_iterator():
        i1, i2, j1, j2 = d[bg.connections(h)[0]]
        hairpins.append((i2, j1))                          # innermost pair of the stem

    internals, bulges = [], []
    for loop in bg.iloop_iterator():
        outer, inner = sorted(bg.connections(loop), key=lambda s: d[s][0])
        bp1, bp2 = (d[outer][1], d[outer][2]), (d[inner][0], d[inner][3])
        left, right = bp2[0] - bp1[0] - 1, bp1[1] - bp2[1] - 1
        (bulges if left == 0 or right == 0 else internals).append((bp1, bp2))

    # multiloops and the exterior loop: an 'm' element joins two helices; its flanking
    # nucleotides (x, y) close the helix on its left and open the helix on its right,
    # unless one of them belongs to the closing pair of a multiloop
    branches, cbranches, multiloops = [], [], 0
    for loop in bg.find_mlonly_multiloops():
        regular = 'regular_multiloop' in bg.describe_multiloop(loop)
        multiloops += regular
        for m in loop:
            if not m.startswith('m'):
                continue
            x, y = bg.get_flanking_handles(m)[:2]
            left_closes, right_opens = partner[x] < x, partner[y] > y
            if left_closes and right_opens:
                branches.append(((partner[x], x), (y, partner[y])))
            elif left_closes and regular:                 # y = 3' end of the closing pair
                cbranches.append(((partner[y], y), (partner[x], x)))
    return {'pairs': sorted(pairs), 'stacks': stacks, 'hairpins': hairpins,
            'internals': internals, 'bulges': bulges, 'branches': branches,
            'cbranches': cbranches, 'multiloops': multiloops}


def ones(dot_bracket):
    """Names of the variables equal to 1 in the full model (SSQ_* aside: see values())."""
    e = elements(dot_bracket)
    paired = {k for p in e['pairs'] for k in p}
    names = {f'P_{i}_{j}' for i, j in e['pairs']}
    names |= {f'STEM_{a}_{b}_{c}_{d}' for (a, b), (c, d) in e['stacks']}
    names |= {f'HAIRPIN_{i}_{j}' for i, j in e['hairpins']}
    names |= {f'INTERNAL_{a}_{b}_{c}_{d}' for (a, b), (c, d) in e['internals']}
    names |= {f'BULGE_{a}_{b}_{c}_{d}' for (a, b), (c, d) in e['bulges']}
    names |= {f'BRANCH_{a}_{b}_{c}_{d}' for (a, b), (c, d) in e['branches']}
    names |= {f'BP_{i}_{j}' for bp in e['branches'] for i, j in bp}
    names |= {f'CBRANCH_{a}_{b}_{c}_{d}' for (a, b), (c, d) in e['cbranches']}
    names |= {f'{copy}_{u}' for u in range(1, len(dot_bracket) + 1) if u not in paired
              for copy in 'XYZ'}
    return names, e


def values(model, dot_bracket):
    """Complete start: {name: 0/1} for every variable of the model, and the names that should
    be 1 but have no variable in the model (the structure breaks a limit of the model)."""
    one, e = ones(dot_bracket)
    names = model.getAttr('VarName', model.getVars())
    vals = {}
    for name in names:
        ssq = SSQ.match(name)
        if ssq:                                            # 1 iff no pair inside (s, e)
            s, t = int(ssq.group(1)), int(ssq.group(2))
            vals[name] = int(not any(s < i and j < t for i, j in e['pairs']))
        else:
            vals[name] = int(name in one)
    missing = sorted(one - set(names))
    return vals, missing, e


BPD = re.compile(r'^BPD-(\d+)-(\d+)$')


def build(model, dot_bracket, rounds=5):
    """Complete start of a structure, repaired where removing pairs helps.

    The simplified model has no multiloop variables, so its structure may have helices that
    close fewer than 7 nucleotides next to another helix, e.g. '(...)(...)': in the full model
    such a helix is a branch, and a branch pair must close at least 7 (constraint BPD-i-j).
    These helices (all pairs inside (i, j)) are removed and the start is built again. The
    other violations (more than 15 unpaired in a row, too long hairpin, ...) cannot be removed
    by taking pairs out; such a start stays infeasible.
    Returns (values, missing names, number of violations, their first names, removed pairs,
    the structure of the start).
    """
    removed = 0
    for _ in range(rounds):
        vals, missing, e = values(model, dot_bracket)
        n, names = check(model, vals, show=None)
        short = [tuple(map(int, m.groups())) for m in map(BPD.match, names) if m]
        if n == 0 or not short:
            break
        kept = [(a, b) for a, b in e['pairs'] if not any(i <= a and b <= j for i, j in short)]
        removed += len(e['pairs']) - len(kept)
        fold = ['.'] * len(dot_bracket)
        for a, b in kept:
            fold[a - 1], fold[b - 1] = '(', ')'
        dot_bracket = ''.join(fold)
    return vals, missing, n, names[:10], removed, dot_bracket


def check(model, vals, show=10):
    """Constraints of the model violated by the start: (number, first `show` names; all if None)."""
    variables = model.getVars()
    x = np.array([vals[v] for v in model.getAttr('VarName', variables)], dtype=float)
    constrs = model.getConstrs()
    lhs = model.getA() @ x
    rhs = np.array(model.getAttr('RHS', constrs))
    sense = np.array(model.getAttr('Sense', constrs))
    bad = (((sense == '<') & (lhs > rhs + TOLERANCE)) | ((sense == '>') & (lhs < rhs - TOLERANCE))
           | ((sense == '=') & (np.abs(lhs - rhs) > TOLERANCE)))
    idx = np.flatnonzero(bad)
    return len(idx), [constrs[k].ConstrName for k in (idx if show is None else idx[:show])]


def objective(model, vals):
    """Objective value (energy x 100) of the start."""
    variables = model.getVars()
    obj = model.getAttr('Obj', variables)
    return sum(c * vals[n] for c, n in zip(obj, model.getAttr('VarName', variables)) if c)


def write_sol(path, vals):
    """Gurobi .sol file of the start; variables equal to 0 are left out (see the header)."""
    with open(path, 'w') as fp:
        fp.write('# complete MIP start for the full LILP model; variables not listed are 0\n')
        for name, value in vals.items():
            if value:
                fp.write(f'{name} {value}\n')


def apply(model, vals):
    """Set the complete start (all variables) on the model."""
    variables = model.getVars()
    model.NumStart = 1
    model.update()
    model.setAttr('Start', variables, [vals[n] for n in model.getAttr('VarName', variables)])
    model.update()
