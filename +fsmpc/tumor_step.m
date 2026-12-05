function [zn,absorbed,eventTime] = tumor_step(x,u,p,h,model,zn,recordTime)

if nargin<7, recordTime=false; end
S=size(x,1); absorbed=false(S,1); eventTime=nan(S,1);
[enabled,floorZ]=fsmpc.extinction_enabled(model);
if ~enabled, return; end
if isscalar(u), u=repmat(u,S,1); end
if isscalar(h), h=repmat(h,S,1); end
initial=x(:,3)<=floorZ;
absorbed=initial | zn<=floorZ;

if all(initial) || (~recordTime && all(absorbed))
    zn(absorbed)=floorZ;
    if recordTime, eventTime(initial)=0; end
    return
end
minimumTime=h;
raw=model; raw.extinction.enabled=false;

g=p(:,1); ell=p(:,3); kap=p(:,4); b=x(:,1)-u./g;
v0=ell.*(log(model.theta)-x(:,3))-kap.*max(x(:,1)-model.Cth,0);

regrowthCeiling=floorZ+(log(model.theta)-floorZ).*(-expm1(-ell.*h));
roundoff=64*eps.*max(1,abs(zn)+abs(regrowthCeiling));
possibleInterior=~absorbed & zn<=regrowthCeiling+roundoff;
candidate=possibleInterior & x(:,1)>model.Cth & b>0 & v0<0;
idx=find(candidate);
if ~isempty(idx)
    a=-v0(idx)./(kap(idx).*g(idx).*b(idx)); w=(ell(idx)-g(idx)).*a;
    ratio=ones(size(w)); small=abs(w)<1e-6;
    ratio(small)=1-w(small)/2+w(small).^2/3-w(small).^3/4+w(small).^4/5;
    valid=1+w>0; regular=valid & ~small;
    ratio(regular)=log1p(w(regular))./w(regular);
    star=a.*ratio;
    valid=valid & star>0 & star<h(idx) & ...
        u(idx)./g(idx)+b(idx).*exp(-g(idx).*star)>model.Cth;
    idx=idx(valid); star=star(valid);
    if ~isempty(idx)
        state=fsmpc.exact_step(x(idx,:),u(idx),p(idx,:),star,raw);
        minimumTime(idx)=star;
        absorbed(idx)=absorbed(idx) | state(:,3)<=floorZ;
    end
end
zn(absorbed)=floorZ;
if ~recordTime, return; end
eventTime(initial)=0;
idx=find(absorbed & ~initial);
if isempty(idx), return; end
low=zeros(numel(idx),1); high=minimumTime(idx);
for it=1:44
    mid=(low+high)/2;
    state=fsmpc.exact_step(x(idx,:),u(idx),p(idx,:),mid,raw);
    before=state(:,3)>floorZ;
    low(before)=mid(before); high(~before)=mid(~before);
end
eventTime(idx)=(low+high)/2;
end
