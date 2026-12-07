import os
import time
from utils.constants_paths import *
from utils.prepro_run import *
from lilp import *
from start_solution import *
from callbacks import *
from warmstart import full_start

# def make_callback():
#     best_obj = float("inf")
#     best_obj_time = None

#     def callback(model, where):
#         nonlocal best_obj, best_obj_time

#         if where == GRB.Callback.MIPSOL:
#             obj = model.cbGet(GRB.Callback.MIPSOL_OBJ)

#             if obj < best_obj:
#                 best_obj = obj
#                 best_obj_time = model.cbGet(GRB.Callback.RUNTIME)

#     return callback, lambda: (best_obj, best_obj_time)

def _with_start_info(callback, info):
    # warm start (warmstart/): besides the original callback, record the MIP start
    # messages of the Gurobi log and the first / number of new solutions
    info['start_messages'], info['n_sols'] = [], 0

    def wrapped(model, where):
        callback(model, where)
        if where == GRB.Callback.MESSAGE:
            message = model.cbGet(GRB.Callback.MSG_STRING)
            if 'mip start' in message.lower():
                info['start_messages'].append(message.strip())
        elif where == GRB.Callback.MIPSOL:
            info['n_sols'] += 1
            if 'first_sol_time' not in info:
                info['first_sol_time'] = model.cbGet(GRB.Callback.RUNTIME)
                info['first_sol_obj'] = model.cbGet(GRB.Callback.MIPSOL_OBJ)

    return wrapped

def optimize_lilp(rna: str, lp_file_name: str, model_name: str, stem: bool, hairpin: bool, internal: bool, bulge: bool, branch: bool, cbranch: bool, lp_dir: str, incumbent_dir: str, sol_dir: str, first = None, last = None, start = None, start_name = None, solstart_dir = None, start_values = None, time_limit = None, info = None, start_structure = None) -> None:
    # start_structure: dot-bracket of the warm start -> complete MIP start (warmstart/full_start.py);
    # start_values: {variable name: value} partial MIP start (pairs only, the fallback), time_limit:
    # overrides LILP_TIME_LIMIT (common budget of the warm start), info: dict filled with start statistics

    model_start_time = time.time()
    rna_model = LILP(rna, model_name)
    rna_model.create_variables(stem, hairpin, internal, bulge, branch, cbranch, first, last)
    rna_model.create_constraints(stem, hairpin, internal, bulge, branch, cbranch, first, last)
    rna_model.create_objective(stem, hairpin, internal, bulge, branch, cbranch)

    # rna_model.model.addConstr(rna_model.model.getVarByName(f'P_15_20') == 1)
    # rna_model.model.addConstr(rna_model.model.getVarByName(f'P_8_27') == 1)
    # rna_model.model.addConstr(rna_model.model.getVarByName(f'P_24_40') == 1)
    # rna_model.model.addConstr(rna_model.model.getVarByName(f'X_41') == 1)
    # rna_model.model.addConstr(rna_model.model.getVarByName(f'X_42') == 1)
    # rna_model.model.addConstr(rna_model.model.getVarByName(f'X_43') == 1)
    # rna_model.model.addConstr(rna_model.model.getVarByName(f'X_44') == 1)
    # rna_model.model.addConstr(rna_model.model.getVarByName(f'X_45') == 1)
    # rna_model.model.addConstr(rna_model.model.getVarByName(f'X_46') == 1)
    # rna_model.model.addConstr(rna_model.model.getVarByName(f'Y_7_47_24_40') == 1)      
    # rna_model.model.addConstr(rna_model.model.getVarByName(f'HAIRPIN_13_19') == 1)

    model_time = time.time() - model_start_time
    print(f'MODEL CONSTRUCTION TIME :: {model_time}')
    if os.environ.get('LILP_WRITE_LP', '1') == '1':   # .lp of a 150 nt model has hundreds of MB
        rna_model.model.write(f'{lp_dir}/{lp_file_name}-{model_name}.lp')

    rna_model.model.setParam("LogFile", f'{grb_log_dir}/{lp_file_name}-log-{model_name}')
    if os.environ.get('LILP_WRITE_INCUMBENTS', '1') == '1':   # every incumbent as a .sol file
        rna_model.model.setParam(GRB.Param.SolFiles, f'{incumbent_dir}/{lp_file_name}-incumbent-{model_name}') 
    
    # rna_model.model.setParam("Cuts", 3)
    # rna_model.model.setParam("BQPCuts", 2)
    # rna_model.model.setParam("PSDCuts", 2)
    # rna_model.model.setParam("ModKCuts", 2)    
    # rna_model.model.setParam("CliqueCuts", 1)
    # rna_model.model.setParam("RLTCuts", 1)
    # rna_model.model.setParam("ZeroHalfCuts", 1)
    # rna_model.model.setParam("RelaxLiftCuts", 2)
    # rna_model.model.setParam("MIPFocus", 3)
    # rna_model.model.setParam("Heuristics", 0)
    # rna_model.model.setParam('Cuts', 2)        # aggressiveness 0-3
    # rna_model.model.setParam('GomoryPasses', 5) # explicit Gomory cut rounds
    # rna_model.model.setParam('CoverCuts', 2)    # knapsack cover aggressiveness
    # rna_model.model.setParam('MIRCuts', 2)      # MIR cut aggressiveness
    # rna_model.model.setParam('CliqueCuts', 2)   # clique cut aggressiveness
    rna_model.model.setParam("TimeLimit", time_limit if time_limit is not None else int(os.environ.get("LILP_TIME_LIMIT", 7200)))
    rna_model.model.setParam("MIPGap", 0.002)
    rna_model.model.setParam("Threads", int(os.environ.get("LILP_THREADS", 24)))
    rna_model.model.setParam("DisplayInterval", 3)
    rna_model.model.setParam("Method", 3)     
    rna_model.model.setParam("NodefileStart", 0.3)  # start disk swapping earlier
    
    # if start:
    #     rna_model.model.NumStart = 1
    #     rna_model.model.update()
    #     solvars = read_sol(f'{solstart_dir}/{lp_file_name}-{start_name}.sol')

    #     # start values
    #     for v in rna_model.model.getVars(): 
    #         if v.VarName in solvars.keys():
    #             v.Start = round(int(solvars[v.VarName]), 1)
    #     rna_model.model.update()
    if start:
        rna_model.model.NumStart = 1
        rna_model.model.update()
        
        dotbracket_file = f'{dot_bracket_start_dir}/{lp_file_name}-dotbrackets-{start_name}.txt'
        sol_start = f'{solstart_dir}/{lp_file_name}-{model_name}-start.sol'
        generate_start_sol(dotbracket_file, sol_start)
        solvars = read_sol(sol_start)

        # start values
        for v in rna_model.model.getVars(): 
            if v.VarName in solvars.keys():
                v.Start = round(int(solvars[v.VarName]), 1)
        rna_model.model.update()

    if start_structure is not None:
        # warm start: every variable of the full model from the elements of the start structure.
        # A structure that breaks a limit of the model has no feasible complete start; then
        # LILP_START_FALLBACK = partial (pairs only, Gurobi completes them) or none
        map_start = time.time()
        vals, missing, n_violated, violated, repaired, repaired_structure = full_start.build(rna_model.model, start_structure)
        kind = 'full' if n_violated == 0 else os.environ.get('LILP_START_FALLBACK', 'partial')
        if kind == 'full':
            full_start.apply(rna_model.model, vals)
            if os.environ.get('LILP_WRITE_START_SOL', '1') == '1':
                full_start.write_sol(f'{sol_dir}/{lp_file_name}-{model_name}-start.sol', vals)
            start_values = None
        elif kind == 'none':
            start_values = None
        map_seconds = time.time() - map_start
        # the mapping is a part of the start's cost: it comes out of the common budget
        rna_model.model.setParam("TimeLimit", max(rna_model.model.Params.TimeLimit - map_seconds, 1.0))
        print(f'WARM START: {kind} start, {n_violated} violated constraints {violated}, '
              f'{repaired} pairs of too short branches removed, mapping {map_seconds:.1f} s')
        if info is not None:
            info.update(start_kind=kind, start_violations=n_violated, start_violated=' '.join(violated),
                        start_repaired_pairs=repaired,
                        start_missing=len(missing), start_obj_full=full_start.objective(rna_model.model, vals),
                        start_map_seconds=round(map_seconds, 2))
            if kind == 'full':
                # structure_start: the structure set as the start, after removing too short branches
                info.update(start_vars_set=len(vals), start_vars_missing=len(missing),
                            structure_start=repaired_structure)

    if start_values:
        # warm start: partial MIP start, Gurobi completes the variables that are not given
        rna_model.model.NumStart = 1
        rna_model.model.update()
        n_set = 0
        for var_name, value in start_values.items():
            var = rna_model.model.getVarByName(var_name)
            if var is not None:
                var.Start = value
                n_set += 1
        rna_model.model.update()
        if info is not None:
            info['start_vars_set'] = n_set
            info['start_vars_missing'] = len(start_values) - n_set

    # for v in rna_model.model.getVars():
    #     if v.VarName.startswith("HAIRPIN"):
    #         v.BranchPriority = 10
    #     elif v.VarName.startswith("STEM"):
    #         v.BranchPriority = 10
    #     elif v.VarName.startswith("BRANCH"):
    #         v.BranchPriority = 5
    #     else:
    #         v.BranchPriority = 0

    opt_start_time = time.time()
    callback, get_results = make_callback()
    if info is not None:
        callback = _with_start_info(callback, info)
    rna_model.model.optimize(callback)
    best_obj, best_obj_time = get_results()
    opt_time = time.time() - opt_start_time
    print(f'OPTIMIZATION TIME :: {opt_time}')
    if info is not None:
        info['status'] = rna_model.model.Status
        info['runtime'] = rna_model.model.Runtime
        info['final_obj'] = rna_model.model.ObjVal if rna_model.model.SolCount > 0 else float('nan')

    if rna_model.model.SolCount == 0:
        # no feasible solution found within TimeLimit, there is no .sol to write
        print('NO SOLUTION within the time limit')
        return None, lp_file_name, opt_time, None, None

    rna_model.model.write(f'{sol_dir}/{lp_file_name}-{model_name}.sol')

    print(f'Last incumbent time: {best_obj_time}')
    print(f'Gap: {rna_model.model.MIPGap}')
    print(f'Obj: {rna_model.model.ObjVal:g}')

    if rna_model.model.ObjVal is not None:
        return rna_model.model.ObjVal, lp_file_name, opt_time, rna_model.model.MIPGap, best_obj_time
    else:
        print("Object value was not assigned due to an error.")

# seq_number = 7
# #46/39/34#19#29#18

# chain_file = seq_files[seq_number]
# chain_name_with_ext = os.path.basename(chain_file)
# chain_name_without_ext = os.path.splitext(chain_name_with_ext)[0]
# lp_file_name = chain_name_without_ext
# seq_data = parse_seq_file(chain_file)

# rna = seq_data['sequence']
# print(chain_file)
# print(rna)
# print(len(rna))

# start_name = 'lilp-H1start'
# stem = True
# hairpin = True
# internal = False
# bulge = False
# multi = False
# start = False
# optimize_lilp(rna, start_name, stem, hairpin, internal, bulge, multi, lpstart_dir, incumbent_start_dir, solstart_dir, start)
# model_name = 'lilp'
# stem = True
# hairpin = True
# internal = True
# bulge = True
# multi = True
# start = True
# optimize_lilp(rna, model_name, stem, hairpin, internal, bulge, multi, lp_dir, incumbent_dir, sol_dir)
# optimize_lilp(rna, model_name, stem, hairpin, internal, bulge, multi, lp_dir, incumbent_dir, sol_dir, start, start_name, solstart_dir)

# process solution(s) to dot-bracket
# filepath = f'{sol_dir}/{lp_file_name}-{model_name}.sol'
# pairs2brackets(filepath, rna)

# calculate_sol_energy(filepath, rna)

# script_dir = os.path.dirname(os.path.abspath(__file__))
# parent_dir = os.path.dirname(script_dir)

# for f in range(8):
#     filepath = f'{incumbent_dir}\lilp_{seq_number}_incumbent_{f}.sol'
#     pairs2brackets(filepath, rna)