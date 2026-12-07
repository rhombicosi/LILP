"""Complete MIP start (warmstart/full_start.py): forgi elements -> variables of the full model.

The oracle test checks the mapping against the model itself: with every P_i_j fixed to the
structure, Gurobi chooses all other variables; the complete start must be feasible and have
the same objective (same variable values).
"""
import pytest

from warmstart import full_start
from warmstart.sources import read_pairs


def test_exterior_loop_neighbours_are_a_branch() -> None:
    e = full_start.elements('((...))((...))')
    assert e['pairs'] == [(1, 7), (2, 6), (8, 14), (9, 13)]
    assert sorted(e['stacks']) == [((1, 7), (2, 6)), ((8, 14), (9, 13))]
    assert sorted(e['hairpins']) == [(2, 6), (9, 13)]
    assert e['branches'] == [((1, 7), (8, 14))]
    assert e['cbranches'] == [] and e['multiloops'] == 0


def test_multiloop_branches_and_closing_branch() -> None:
    #           1   5    10   15   20   25
    e = full_start.elements('(((..((...))..((...))..)))')
    assert e['multiloops'] == 1
    assert e['branches'] == [((6, 12), (15, 21))]
    assert e['cbranches'] == [((3, 24), (15, 21))]       # closing pair + last helix
    assert sorted(e['hairpins']) == [(7, 11), (16, 20)]


def test_internal_loop_and_bulge() -> None:
    assert full_start.elements('((..((...))...))')['internals'] == [((2, 15), (5, 11))]
    e = full_start.elements('((((...))..))')
    assert e['bulges'] == [((2, 12), (3, 9))] and e['internals'] == []


def test_names_of_ones() -> None:
    one, _ = full_start.ones('((...))((...))')
    assert {'P_1_7', 'STEM_1_7_2_6', 'HAIRPIN_2_6', 'BRANCH_1_7_8_14', 'BP_1_7', 'BP_8_14',
            'X_3', 'Y_3', 'Z_3'} <= one
    assert 'X_1' not in one and not any(n.startswith('CBRANCH') for n in one)


def test_read_pairs_from_sol_file(tmp_path) -> None:
    sol = tmp_path / 'init.sol'
    sol.write_text('# Objective value = -1200\nP_1_9 1\nP_2_8 0\nX_4 1\nP_10_20 1\nSTEM_1_9_2_8 0\n')
    assert read_pairs(sol) == [(1, 9), (10, 20)]


def _sequence(db):
    """G-C pairs, A unpaired: the structure is made of valid pairs."""
    seq, stack = ['A'] * len(db), []
    for k, c in enumerate(db):
        if c == '(':
            stack.append(k)
        elif c == ')':
            o = stack.pop()
            seq[o], seq[k] = ('G', 'C') if (o + k) % 2 else ('C', 'G')
    return ''.join(seq)


@pytest.mark.parametrize('db', [
    '..((((....))))...((((....))))((((...)))).',                  # exterior loop, 3 helices
    '..((((((...((((....))))...((((....))))..))))))...',          # multiloop
    '(((((.(((..((((....))))..((((..((((....))))..))))...((((....))))..))).)))))',
])
def test_complete_start_matches_the_model(db) -> None:
    from lilp import LILP
    seq = _sequence(db)
    m = LILP(seq, 'test')
    flags = (True,) * 6
    m.create_variables(*flags, 1, len(seq))
    m.create_constraints(*flags, 1, len(seq))
    m.create_objective(*flags)
    model = m.model
    model.setParam('OutputFlag', 0)
    vals, missing, _ = full_start.values(model, db)
    assert missing == []
    assert full_start.check(model, vals)[0] == 0
    want = {f'P_{i}_{j}' for i, j in full_start.elements(db)['pairs']}
    for v in model.getVars():
        if v.VarName.startswith('P_'):
            v.LB = v.UB = int(v.VarName in want)
    model.optimize()
    assert model.ObjVal == pytest.approx(full_start.objective(model, vals))
    assert all(round(v.X) == vals[v.VarName] for v in model.getVars())


def test_structure_breaking_a_limit_has_violations() -> None:
    from lilp import LILP
    db = '((((' + '.' * 18 + '))))'                               # hairpin of 18 > U_MAX - 1
    seq = _sequence(db)
    m = LILP(seq, 'test')
    flags = (True,) * 6
    m.create_variables(*flags, 1, len(seq))
    m.create_constraints(*flags, 1, len(seq))
    m.model.setParam('OutputFlag', 0)
    vals, missing, _ = full_start.values(m.model, db)
    n, names = full_start.check(m.model, vals)
    assert n > 0 and any(name.startswith('UNR') for name in names)
    assert 'HAIRPIN_4_23' in missing                              # no variable for such a hairpin


def test_too_short_branches_are_removed() -> None:
    # two helices closing 3 nt between two long ones (like a start from the simplified model):
    # in the full model they are branches closing fewer than 7 nt (BPD); without them the start
    # is feasible and equal to the model with the remaining pairs fixed
    from lilp import LILP
    db = '((((....))))' + '(...)' + '(...)' + '((((....))))'
    seq = _sequence(db)
    m = LILP(seq, 'test')
    flags = (True,) * 6
    m.create_variables(*flags, 1, len(seq))
    m.create_constraints(*flags, 1, len(seq))
    m.create_objective(*flags)
    model = m.model
    model.setParam('OutputFlag', 0)
    assert full_start.check(model, full_start.values(model, db)[0])[0] > 0
    vals, missing, n, names, removed, repaired = full_start.build(model, db)
    assert (n, removed) == (0, 2)
    assert repaired == '((((....))))' + '.' * 10 + '((((....))))'
    want = {f'P_{i}_{j}' for i, j in full_start.elements(repaired)['pairs']}
    for v in model.getVars():
        if v.VarName.startswith('P_'):
            v.LB = v.UB = int(v.VarName in want)
    model.optimize()
    assert model.ObjVal == pytest.approx(full_start.objective(model, vals))
