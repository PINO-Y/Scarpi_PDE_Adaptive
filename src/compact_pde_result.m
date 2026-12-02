function result=compact_pde_result(sim,model,beta)
%COMPACT_PDE_RESULT Save final states and diagnostics, without full histories.
result=rmfield(sim,{'raw','soe','single','cmpinfo_single','cpu_setup_single','defect_l2_single'});
result.model=model; result.beta=beta; result.run_reference=~isempty(sim.raw);
result.cmpinfo=compact_soe_partition(sim.cmpinfo);
m=prod(sim.grid);
result.final_u=reshape(sim.soe.U(1:m,end),sim.grid);
if strcmp(model,'fhn'), result.final_v=reshape(sim.soe.U(m+1:2*m,end),sim.grid); end
for name={'raw','soe'}
    method=name{1}; value=sim.(method);
    if isempty(value), result.(method)=[]; continue; end
    result.(method)=struct('cpu_total',value.cpu_total, ...
        'step_residual',value.step_residual,'newton_iterations',value.newton_iterations, ...
        'gmres_iterations',value.gmres_iterations, ...
        'final_u',reshape(value.U(1:m,end),sim.grid));
    if strcmp(model,'fhn'), result.(method).final_v=reshape(value.U(m+1:2*m,end),sim.grid); end
end
end
