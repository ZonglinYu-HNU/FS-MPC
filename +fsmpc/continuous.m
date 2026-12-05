function r = continuous(p,cfg)
days=cfg.calendar.nCycles;
r.time=(0:cfg.outputStep:days)'; r.state=zeros(numel(r.time),4); r.input=zeros(size(r.time));
r.plans=zeros(days,cfg.horizonCycles); r.cycleStart=zeros(days,4);
r.solveSeconds=zeros(days,1); r.solveStatus=strings(days,1);
design=fsmpc.design(p.info,cfg); warm=[]; par=p.trueP;
v=[p.x0(:);zeros(4,1)]; floorZ=log(cfg.model.extinction.threshold);
extinct=v(3)<=floorZ; r.extinctionTimeDays=NaN;
if extinct, v(3)=floorZ; r.extinctionTimeDays=0; end
r.peakT=v(2);
opts=odeset('RelTol',1e-7,'AbsTol',1e-9,'MaxStep',0.05,'Refine',1,'Events',@events);
for day=1:days
    left=day-1; r.cycleStart(day,:)=v(1:4)';
    [plan,warm,decision]=fs_mpc(v(1:4),design,cfg,warm);
    rate=plan(1); r.plans(day,:)=plan'; r.solveSeconds(day)=decision.elapsedSeconds;
    r.solveStatus(day)=string(decision.status);
    while left<day-1e-12
        sol=ode45(@rhs,[left,day],v,opts);
        finish=sol.x(end); v=sol.y(:,end);
        indices=r.time>=left-1e-12 & r.time<=finish;
        if any(indices)
            sampled=deval(sol,r.time(indices));
            r.state(indices,:)=sampled(1:4,:)'; r.input(indices)=rate;
        end
        r.peakT=max(r.peakT,peak_toxicity(sol,par(2)));
        if ~extinct && any(sol.ie==2)
            extinct=true; r.extinctionTimeDays=finish; v(3)=floorZ;
        elseif finish<day-1e-9
            error('fsmpc:Integration','CT84 integration stopped at day %.12g.',finish);
        end
        left=finish;
    end
end
r.realizedCost=v(5); r.administeredDose=v(7);

    function dv=rhs(~,y)
        dx=[-par(1)*y(1)+rate; y(1)-par(2)*y(2); ...
            par(3)*(log(cfg.model.theta)-y(3))-par(4)*max(y(1)-cfg.model.Cth,0); y(1)];
        if extinct, dx(3)=0; end
        dv=[dx;cfg.objective.Q*y(3)/log(10)+cfg.objective.R*rate^2;0;rate;double(rate<0)];
    end
    function [value,terminal,direction]=events(~,y)
        threshold=1;
        if ~extinct, threshold=y(3)-floorZ; end
        value=[1-max(abs(y(1:4)))/1e10;threshold]; terminal=[1;1]; direction=[-1;-1];
    end
end

function peak=peak_toxicity(sol,eta)
values=deval(sol,sol.x);
slope=values(1,:)-eta*values(2,:);
peak=max(values(2,:));
for k=find(slope(1:end-1).*slope(2:end)<0)
    t=fzero(@derivative,sol.x(k:k+1),optimset('TolX',1e-9));
    peak=max(peak,deval(sol,t,2));
end

    function d=derivative(t)
        y=deval(sol,t);
        d=y(1)-eta*y(2);
    end
end
