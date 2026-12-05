function r = periodic(p,cfg)
model=cfg.model; model.recordExtinctionTime=true;
design=fsmpc.design(p.info,cfg); warm=[];
x=p.x0(:)'; L=cfg.calendar.cycleDays; K=cfg.calendar.nCycles;
h=cfg.outputStep; steps=round(1/h); total=K*L*steps;
r.time=(0:total)'*h; r.state=zeros(total+1,4); r.state(1,:)=x;
r.input=zeros(total,1); r.plans=zeros(K,cfg.horizonCycles); r.cycleStart=zeros(K,4);
r.solveSeconds=zeros(K,1); r.solveStatus=strings(K,1);
r.peakT=x(2); r.realizedCost=0; r.extinctionTimeDays=NaN;
active=fsmpc.schedule(cfg,1);
for cycle=1:K
    r.cycleStart(cycle,:)=x;
    [plan,warm,decision]=fs_mpc(x,design,cfg,warm);
    r.plans(cycle,:)=plan'; r.solveSeconds(cycle)=decision.elapsedSeconds;
    r.solveStatus(cycle)=string(decision.status);
    for day=1:L
        u=double(active(day))*plan(1);
        for sub=1:steps
            k=((cycle-1)*L+day-1)*steps+sub;
            [x,peak,meta]=fsmpc.exact_step(x,u,p.trueP,h,model);
            if isnan(r.extinctionTimeDays) && isfinite(meta.extinctionTime)
                r.extinctionTimeDays=r.time(k)+meta.extinctionTime;
            end
            r.state(k+1,:)=x; r.input(k)=u; r.peakT=max(r.peakT,peak);
        end
        r.realizedCost=r.realizedCost+cfg.objective.Q*x(3)/log(10)+cfg.objective.R*u^2;
    end
end
r.administeredDose=sum(r.input)*h;
end
