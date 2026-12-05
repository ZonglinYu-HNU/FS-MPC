function [plan,warm,decision] = fs_mpc(x,design,cfg,warm)
if nargin < 4
    warm = [];
end
if x(3) <= log(cfg.model.extinction.threshold)
    plan = zeros(cfg.horizonCycles,1);
    warm = plan;
    decision = struct('status','extinction_stop','fallback',false,'elapsedSeconds',0);
    return
end
prediction = cfg;
prediction.model.extinction.threshold = cfg.fs.predictionExtinctionThreshold;
decision = solve_mpc(x(:),design,prediction,warm);
plan = decision.U;
warm = [plan(2:end);plan(end)];
end

function sol = solve_mpc(x0,design,cfg,warm)

clock=tic; H=cfg.horizonCycles;
lastV=[]; lastE=[]; evaluations=0; evaluationSeconds=0;
zero=get_eval(zeros(H,1));
tol=cfg.solver.acceptanceTolerance;
sol.tries=struct('exitflag',{},'iterations',{},'funcCount',{},'feasible',{},'cost',{});
if max(zero.c)>tol
    sol=finish(zeros(H,1),zero,-2,0,'model_infeasible',true,true);
    return
end
hasWarm=nargin>=4 && ~isempty(warm);
if ~hasWarm
    warm=cfg.limits.umax*0.4*ones(H,1);
end
allStarts=[min(1,max(0,warm(:)/cfg.limits.umax)), ...
        ones(H,1)*cfg.solver.startFractions];
allStarts=unique(allStarts','rows','stable')';
fastStart=isfield(cfg.solver,'fastStart') && cfg.solver.fastStart && hasWarm;
if fastStart
    if isfield(cfg.solver,'fastStartFractions') && ~isempty(cfg.solver.fastStartFractions)
        starts=[allStarts(:,1),ones(H,1)*cfg.solver.fastStartFractions];
        starts=unique(starts','rows','stable')';
    else
        starts=allStarts(:,1);
    end
else
    starts=allStarts;
end
options=optimoptions('fmincon','Algorithm','sqp','Display','off', ...
    'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, ...
    'MaxIterations',cfg.solver.maxIterations, ...
    'MaxFunctionEvaluations',cfg.solver.maxFunctionEvaluations, ...
    'ConstraintTolerance',cfg.solver.constraintTolerance, ...
    'OptimalityTolerance',cfg.solver.optimalityTolerance, ...
    'StepTolerance',cfg.solver.stepTolerance);
best=inf; bestV=[]; bestE=[]; bestExit=0; bestIt=0;
for pass=1:2
    for j=1:size(starts,2)
        [v,~,flag,output]=fmincon(@objective,starts(:,j),[],[],[],[],zeros(H,1),ones(H,1),@constraints,options);
        v=min(1,max(0,v));
        value=get_eval(v);
        feasible=all(isfinite(v)) && isfinite(value.f) && ...
            max(value.c)<=tol && all(v>=-tol & v<=1+tol);
        index=numel(sol.tries)+1;
        sol.tries(index)=struct('exitflag',flag,'iterations',output.iterations, ...
            'funcCount',output.funcCount,'feasible',feasible,'cost',value.f);
        if feasible && value.f<best
            best=value.f; bestV=v; bestE=value; bestExit=flag; bestIt=output.iterations;
        end
    end
    if ~(fastStart && pass==1 && (isempty(bestV) || bestExit<=0))
        break
    end
    starts=allStarts;
end
if isempty(bestV)
    sol=finish(zeros(H,1),zero,0,0,'numerical_failure',true,false);
elseif bestExit>0
    sol=finish(bestV,bestE,bestExit,bestIt,'converged',false,false);
else
    sol=finish(bestV,bestE,bestExit,bestIt,'feasible_unconverged',false,false);
end

    function e=get_eval(v)
        if isempty(lastV) || ~isequal(v,lastV)
            timer=tic;
            lastE=evaluate_plan(v,x0,design,cfg);
            evaluationSeconds=evaluationSeconds+toc(timer);
            evaluations=evaluations+1; lastV=v;
        end
        e=lastE;
    end
    function [f,g]=objective(v)
        e=get_eval(v); f=e.f; g=e.df;
    end
    function [c,ceq,dc,dceq]=constraints(v)
        e=get_eval(v); c=e.c; ceq=[]; dc=e.dc; dceq=zeros(H,0);
    end
    function s=finish(v,e,flag,it,status,fallback,infeasible)
        s=sol;
        s.U=min(cfg.limits.umax,max(0,v*cfg.limits.umax));
        s.exitflag=flag; s.iterations=it; s.status=status;
        s.maxConstraint=max(e.c); s.feasible=s.maxConstraint<=tol;
        s.fallback=fallback; s.modelInfeasible=infeasible;
        s.cost=e.f; s.predictedPeak=e.predictedPeak; s.predictedA=e.predictedA;
        s.scenarioViolationRate=e.scenarioViolationRate;
        s.evaluations=evaluations; s.evaluationSeconds=evaluationSeconds;
        s.elapsedSeconds=toc(clock);
    end
end

function e = evaluate_plan(v,x0,design,cfg)

U=v(:)*cfg.limits.umax;
if isequal(design.costP,design.safeP)
    a=fsmpc.fast_prediction(U,x0,design.costKernel,cfg);
    b=a;
else
    a=fsmpc.fast_prediction(U,x0,design.costKernel,cfg,'cost');
    safeCfg=cfg;
    if fsmpc.extinction_enabled(cfg.model), safeCfg.model.extinction.enabled=false; end
    b=fsmpc.fast_prediction(U,x0,design.safeKernel,safeCfg,'safe');
end
H=numel(U); D=H*cfg.calendar.cycleDays;
scale=max(1,cfg.objective.Q*D*10+cfg.objective.R*H*cfg.calendar.doseDays*cfg.limits.umax^2);
e.f=mean(a.cost)/scale;
e.df=mean(a.costGradient,1)'*cfg.limits.umax/scale;
e.c=[b.dailyPeak(:)/cfg.limits.Tmax-1;b.endA/cfg.limits.Amax-1];
e.dc=[reshape(b.dailyPeakGradient,[D,H])'/cfg.limits.Tmax, ...
          b.endAGradient'/cfg.limits.Amax]*cfg.limits.umax;
e.scenarioViolationRate=NaN;
e.predictedPeak=max(b.peak);
e.predictedA=max(b.endA);
end
