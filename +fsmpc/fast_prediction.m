function out = fast_prediction(U,x0,k,cfg,parts)

if nargin<5, parts='all'; end
doCost=~strcmp(parts,'safe'); doSafe=~strcmp(parts,'cost');
U=U(:); x0=x0(:); S=k.S; D=k.D; H=k.H;
weights=reshape(U,[1,1,H]);
C=k.Cx*x0(1)+sum(k.Cu.*weights,3);
u=k.active.*U(k.index)';
u=repmat(u,S,1);
cached=(~isfield(cfg.prediction,'engine') || strcmp(cfg.prediction.engine,'cached_parts')) && isfield(k,'step');
T=[];
if doSafe || ~cached
    T=k.Tx*x0(2)+k.TC*x0(1)+sum(k.Tu.*weights,3);
end
if cached
    [peak,m]=prediction_parts(C,T,u,k,cfg,parts);
else
    x=[C(:),T(:),repmat(x0(3),S*D,1),zeros(S*D,1)];
    [~,peak,m]=fsmpc.exact_step(x,u(:),k.expandedP,1,cfg.model);
end
if doCost
integral=reshape(m.killIntegral,[S,D]);
ic=reshape(m.kill_C,[S,D]); iu=reshape(m.kill_u,[S,D]);
if fsmpc.extinction_enabled(cfg.model)
    [sumZ,dSumZ]=tumor_cost(C,u,integral,ic,iu,k,x0,cfg);
else
sumZ=D*log(cfg.model.theta)+(x0(3)-log(cfg.model.theta))*k.initialWeight ...
    -k.p(:,4).*sum(k.killWeight.*integral,2);
killGrad=ic.*k.Cu+iu.*k.du;
dSumZ=-k.p(:,4).*reshape(sum(k.killWeight.*killGrad,2),[S,H]);
end
out.cost=cfg.objective.Q*sumZ/log(10)+cfg.objective.R*cfg.calendar.doseDays*sum(U.^2);
out.costGradient=cfg.objective.Q*dSumZ/log(10) ...
    +2*cfg.objective.R*cfg.calendar.doseDays*U';
end
if doSafe
out.dailyPeak=reshape(peak,[S,D]);
pC=reshape(m.peak_C,[S,D]); pT=reshape(m.peak_T,[S,D]);
pU=reshape(m.peak_u,[S,D]);
out.dailyPeakGradient=pC.*k.Cu+pT.*k.Tu+pU.*k.du;
[out.peak,where]=max(out.dailyPeak,[],2);
gradient=reshape(out.dailyPeakGradient,[S*D,H]);
out.peakGradient=gradient((where-1)*S+(1:S)',:);
out.endA=x0(4)+k.AC*x0(1)+k.Au*U;
out.endAGradient=k.Au;
end
end

function [peak,m] = prediction_parts(C,T,u,k,cfg,parts)

if nargin<6, parts='all'; end
doCost=~strcmp(parts,'safe'); doSafe=~strcmp(parts,'cost');
S=k.S; D=k.D; g=k.p(:,1); e=k.p(:,2); ell=k.p(:,3); s=k.step;
Cn=s.eg.*C+s.pg.*u;
ceq=u./g; b=C-ceq;
flat=abs(b)<=32*eps*max(1,abs(ceq));
m=struct();
if doCost
on0=C>cfg.model.Cth; on1=Cn>cfg.model.Cth; on1(flat)=on0(flat);
full=on0 & on1; cross=on0~=on1;
integral=zeros(S,D); ic=integral; iu=integral;
idx=find(full); row=mod(idx-1,S)+1;
ic(idx)=s.killC(idx); iu(idx)=s.killU(idx);
integral(idx)=ic(idx).*C(idx)+iu(idx).*u(idx)-cfg.model.Cth*s.killBase(idx);
idx=find(cross); row=mod(idx-1,S)+1;
if ~isempty(idx)
    tc=-log1p((cfg.model.Cth-C(idx))./b(idx))./g(row);
    tc=max(0,min(1,tc)); a=zeros(size(tc)); z=ones(size(tc));
    rise=~on0(idx); a(rise)=tc(rise); z(~rise)=tc(~rise);
    f1=exp(ell(row).*a).*fsmpc.exp_phi(-ell(row),z-a);
    f2=exp((ell(row)-g(row)).*a).*fsmpc.exp_phi(g(row)-ell(row),z-a);
    ic(idx)=s.el(idx).*f2;
    iu(idx)=s.el(idx).*(f1-f2)./g(row);
    integral(idx)=ic(idx).*C(idx)+iu(idx).*u(idx)-cfg.model.Cth*s.el(idx).*f1;
end
integral=max(0,integral);
m.killIntegral=integral(:); m.kill_C=ic(:); m.kill_u=iu(:);
end
if ~doSafe, peak=[]; return; end
Tn=s.ee.*T+s.ht.*C+s.jt.*u;
peak=T; atEnd=Tn>T; peak(atEnd)=Tn(atEnd);
pC=zeros(S,D); pT=ones(S,D); pU=zeros(S,D); pt=zeros(S,D);
idx=find(atEnd); row=mod(idx-1,S)+1;
pC(idx)=s.ht(idx); pT(idx)=s.ee(idx); pU(idx)=s.jt(idx); pt(idx)=1;
v0=C-e.*T; v1=Cn-e.*Tn;
equal=abs(e-g)<=1e-7.*max(g,e);
maximum=v0>0 & v1<0; star=zeros(S,D);
idx=find((maximum | flat) & ~equal); row=mod(idx-1,S)+1;
if ~isempty(idx)
    aa=b(idx)./(e(row)-g(row));
    bb=T(idx)-ceq(idx)./e(row)-aa;
    ratio=-e(row).*bb./(g(row).*aa);
    valid=isfinite(ratio) & ratio>0;
    t=zeros(size(idx)); t(valid)=log(ratio(valid))./(e(row(valid))-g(row(valid)));
    star(idx)=t;
end
idx=find(equal & v0.*v1<0); row=mod(idx-1,S)+1;
if ~isempty(idx)
    low=zeros(size(idx)); high=ones(size(idx));
    for it=1:42
        mid=(low+high)/2;
        [eg,ee,pg,ht,jt]=fsmpc.transition_coefficients(g(row),e(row),mid);
        cm=eg.*C(idx)+pg.*u(idx); tm=ee.*T(idx)+ht.*C(idx)+jt.*u(idx);
        left=v0(idx).*(cm-e(row).*tm)>0;
        low(left)=mid(left); high(~left)=mid(~left);
    end
    star(idx)=(low+high)/2;
end
idx=find(isfinite(star) & star>0 & star<1); row=mod(idx-1,S)+1;
if ~isempty(idx)
    [~,ee,~,ht,jt]=fsmpc.transition_coefficients(g(row),e(row),star(idx));
    value=ee.*T(idx)+ht.*C(idx)+jt.*u(idx);
    take=value>peak(idx); chosen=idx(take);
    peak(chosen)=value(take); pC(chosen)=ht(take); pT(chosen)=ee(take);
    pU(chosen)=jt(take); pt(chosen)=star(chosen);
end
m.peak_C=pC(:); m.peak_T=pT(:); m.peak_u=pU(:); m.peakTime=pt(:);
end

function [sumZ,dSumZ,killWeight] = tumor_cost(C,u,integral,ic,iu,k,x0,cfg)

S=k.S; D=k.D; H=k.H; ell=k.p(:,3); kap=k.p(:,4);
[~,floorZ]=fsmpc.extinction_enabled(cfg.model); level=log(cfg.model.theta);
if x0(3)<=floorZ
    sumZ=D*floorZ*ones(S,1); dSumZ=zeros(S,H);
    if nargout>2, killWeight=zeros(S,D); end
    return
end

if ~any(integral(:)~=0)
    if isfield(k,'killWeight') && isequal(size(k.killWeight),[S,D])
        killWeight=k.killWeight;
    else
        oneMinusDecay=-expm1(-ell);
        killWeight=-expm1(-ell.*(D:-1:1))./oneMinusDecay;
    end
    if isfield(k,'initialWeight') && numel(k.initialWeight)==S
        initialWeight=k.initialWeight;
    else
        oneMinusDecay=-expm1(-ell);
        initialWeight=exp(-ell).*(-expm1(-ell*D))./oneMinusDecay;
    end
    killGrad=ic.*k.Cu+iu.*k.du;
    sumZ=D*level+(x0(3)-level)*initialWeight;
    dSumZ=-kap.*reshape(sum(killWeight.*killGrad,2),S,H);
    return
end

if isfield(k,'tumorLambda') && isequal(k.tumorLambda,ell)
    powers=k.tumorPowers; levels=k.tumorLevels; groups=k.tumorGroups;
    decay=k.tumorGroupDecay; oneMinusDecay=k.tumorOneMinusDecay;
else
    powers=exp(-ell.*(1:D)); [levels,~,groups]=unique(ell);
    decay=exp(-levels); oneMinusDecay=-expm1(-ell);
end
weighted=zeros(S,D);
for group=1:numel(levels)
    rows=groups==group;
    weighted(rows,:)=filter(1,[1,-decay(group)],integral(rows,:),[],2);
end
rawZ=level+(x0(3)-level)*powers-kap.*weighted;
previous=[repmat(x0(3),S,1),rawZ(:,1:end-1)];

ceiling=floorZ+(level-floorZ).*(-expm1(-ell));
roundoff=64*eps.*max(1,abs(rawZ)+abs(ceiling));
endpoint=(previous<=floorZ) | (rawZ<=floorZ);

b=C-u./k.p(:,1);
v0=ell.*(level-previous)-kap.*max(C-cfg.model.Cth,0);
candidate=~endpoint & previous>floorZ & rawZ<=ceiling+roundoff & ...
    C>cfg.model.Cth & b>0 & v0<0;

if ~any(endpoint(:)) && ~any(candidate(:))
    if isfield(k,'killWeight') && isequal(size(k.killWeight),[S,D])
        killWeight=k.killWeight;
    else
        killWeight=-expm1(-ell.*(D:-1:1))./oneMinusDecay;
    end
    if isfield(k,'initialWeight') && numel(k.initialWeight)==S
        initialWeight=k.initialWeight;
    else
        initialWeight=exp(-ell).*(-expm1(-ell*D))./oneMinusDecay;
    end
    killGrad=ic.*k.Cu+iu.*k.du;
    sumZ=D*level+(x0(3)-level)*initialWeight- ...
        kap.*sum(killWeight.*integral,2);
    dSumZ=-kap.*reshape(sum(killWeight.*killGrad,2),S,H);
    return
end

crossed=endpoint(:);
idx=find(candidate(:));
if ~isempty(idx)
    Cvec=C(:); uvec=u(:); previousVec=previous(:); rawZvec=rawZ(:);
    states=[Cvec(idx),zeros(numel(idx),1),previousVec(idx),zeros(numel(idx),1)];
    if isfield(k,'expandedP') && size(k.expandedP,1)==S*D
        expandedP=k.expandedP(idx,:);
    else
        expandedP=repmat(k.p,D,1);
        expandedP=expandedP(idx,:);
    end
    [~,crossed(idx)]=fsmpc.tumor_step(states,uvec(idx),expandedP,1,cfg.model,rawZvec(idx));
end
crossed=reshape(crossed,S,D);
alive=cumsum(crossed,2)==0;
values=rawZ; values(~alive)=floorZ; sumZ=sum(values,2);

remaining=max(0,sum(alive,2)-(1:D)+1);
killWeight=-expm1(-ell.*remaining)./oneMinusDecay;
killGrad=ic.*k.Cu+iu.*k.du;
dSumZ=-kap.*reshape(sum(killWeight.*killGrad,2),S,H);
end
