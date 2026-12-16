#!/usr/bin/env python3
"""Check conditional design DAGs and record feedback in the literal old budgets.

This does NOT prove that the actual source suppliers satisfy these graphs.
In particular H_local and H_late are substantive open proof obligations.
"""
import json
from pathlib import Path

COMMON={
 'outer_data':[],
 'source_skeleton':['outer_data'],
 'real_one_sided_bound':['outer_data','source_skeleton'],
 'auxiliary_real_margin':['real_one_sided_bound'],
 'real_envelope':['auxiliary_real_margin','source_skeleton'],
 'off_axis_root_cap':['real_envelope','outer_data'],
 'planned_final_margin':['off_axis_root_cap','auxiliary_real_margin'],
 'local_physical_disks':['planned_final_margin','outer_data'],
 'final_grid':['planned_final_margin','off_axis_root_cap','local_physical_disks'],
 'uniform_local_caps':['local_physical_disks','final_grid','real_envelope'],
 'internal_scale':['final_grid','local_physical_disks','source_skeleton'],
 'internal_stage_count':['internal_scale','outer_data'],
}
H=dict(COMMON,real_precision=['uniform_local_caps','internal_stage_count'],
       earlier_demands=['real_precision','uniform_local_caps','internal_stage_count'],
       short_continuation_degrees=['earlier_demands'],
       fixed_accuracy_floor=['earlier_demands','source_skeleton'],
       fixed_nonprincipal_stage=['fixed_accuracy_floor'],
       eventual_length_floor=['fixed_nonprincipal_stage','fixed_accuracy_floor'],
       principal_length=['eventual_length_floor','planned_final_margin'],
       physical_windows=['earlier_demands','source_skeleton','fixed_accuracy_floor'],
       auxiliary_long_degrees=['principal_length','fixed_nonprincipal_stage','short_continuation_degrees','uniform_local_caps'],
       phase_precision=['physical_windows','earlier_demands','real_envelope'],
       evaluation_clocks=['phase_precision','auxiliary_long_degrees'])
H['horizontal_right_start_margin']=['outer_data','source_skeleton']
H['planned_final_margin']=['off_axis_root_cap','horizontal_right_start_margin']
T=dict(COMMON,degree_log_reserve=['uniform_local_caps','internal_stage_count'],
       start_precision_majorant=['degree_log_reserve'],
       head_argument_threshold=['start_precision_majorant','real_envelope'],
       turned_argument_bound=['head_argument_threshold','final_grid'],
       vertical_degree=['turned_argument_bound','degree_log_reserve'],
       real_precision=['vertical_degree','start_precision_majorant'],
       fixed_accuracy_floor=['real_precision','source_skeleton'],
       fixed_nonprincipal_stage=['fixed_accuracy_floor'],
       eventual_length_floor=['fixed_nonprincipal_stage','fixed_accuracy_floor'],
       principal_length=['eventual_length_floor','planned_final_margin'],
       source_clocks=['fixed_accuracy_floor','principal_length'],
       auxiliary_long_degrees=['principal_length','fixed_nonprincipal_stage','vertical_degree','uniform_local_caps'],
       actual_head_node_count=['source_clocks','head_argument_threshold'])

OLD_STAGE_LOOP={
 'starting_accuracy':['backward_demand'],
 'required_source_degree':['starting_accuracy'],
 'raw_root_count_cap':['required_source_degree'],
 'backward_demand':['raw_root_count_cap'],
}
OLD_FULL_WINDOW_LOOP={
 'real_precision':['join_demand'],
 'full_argument_extent':['real_precision'],
 'required_mesh_denominator':['full_argument_extent'],
 'stage_count':['required_mesh_denominator'],
 'join_demand':['stage_count'],
}

def check(g):
    order=[]; active=set(); done=set()
    def visit(v):
        assert v in g,v
        if v in done:return
        assert v not in active,('cycle',v)
        active.add(v)
        for u in g[v]:visit(u)
        active.remove(v);done.add(v);order.append(v)
    for v in g:visit(v)
    return order

if __name__=='__main__':
    for g in (H,T):
        order=check(g)
        assert order.index('off_axis_root_cap')<order.index('final_grid')<order.index('real_precision')
        assert order.index('real_precision')<order.index('fixed_nonprincipal_stage')
        assert order.index('uniform_local_caps')<order.index('fixed_nonprincipal_stage')
    loops={}
    for name,g in [('source_stage',OLD_STAGE_LOOP),('full_window_vertical',OLD_FULL_WINDOW_LOOP)]:
        try:check(g)
        except AssertionError:loops[name]={'parents':g,'cyclic':True}
        else:raise AssertionError('Expected the documented feedback loop: '+name)
    out={'scope':'Only declared conditional graphs are checked. H_local stage-independent caps and H_late fixed-accuracy stage realization are OPEN; correspondence to actual Lean programs is not proved.',
         'horizontal':{'parents':H,'order':check(H)},
         'truncated_vertical':{'parents':T,'order':check(T)},
         'old_sufficient_budget_loops':loops}
    path=Path(__file__).resolve().parent.parent/'verification/parameter_dag.json'
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('Both CONDITIONAL graphs are acyclic; both old sufficient-budget feedback graphs are cyclic.')
