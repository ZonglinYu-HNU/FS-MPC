function [y,peak,m] = exact_step(x,u,p,h,model)

s=size(p,1);
if size(x,1)==1 && s>1, x=repmat(x,s,1); end
if isscalar(u), u=repmat(u,s,1); end
g=p(:,1); e=p(:,2); l=p(:,3); k=p(:,4);
C=x(:,1); T=x(:,2); z=x(:,3); A=x(:,4);
[eg,ee,pg,ht,jt,ja]=fsmpc.transition_coefficients(g,e,h);
Cn=eg.*C+pg.*u;
Tn=ee.*T+ht.*C+jt.*u;
An=A+pg.*C+ja.*u;
ceq=u./g; b=C-ceq;
a=zeros(s,1); t=h.*ones(s,1);
on0=C>model.Cth; on1=Cn>model.Cth;
flat=abs(b)<=32*eps*max(1,abs(ceq));
on1(flat)=on0(flat);
none=~on0 & ~on1; t(none)=0;
cross=on0~=on1;
tc=zeros(s,1);
tc(cross)=-log1p((model.Cth-C(cross))./b(cross))./g(cross);
tc=max(0,min(h,tc));
a(~on0 & on1)=tc(~on0 & on1);
t(on0 & ~on1)=tc(on0 & ~on1);
f1=exp_integral(l,a,t);
f2=exp_integral(l-g,a,t);
el=exp(-l.*h);
ic=el.*f2;
iu=el.*(f1-f2)./g;
integral=ic.*C+iu.*u-model.Cth*el.*f1;
integral=max(0,integral);
zn=log(model.theta)+(z-log(model.theta)).*el-k.*integral;
[zn,absorbed,eventTime]=fsmpc.tumor_step(x,u,p,h,model,zn, ...
    isfield(model,'recordExtinctionTime') && model.recordExtinctionTime);
y=[Cn,Tn,zn,An];
if nargout<2, return; end

star=nan(s,1);
equal=abs(e-g)<=1e-7.*max(g,e);
q=~equal;
aa=zeros(s,1); bb=zeros(s,1);
aa(q)=b(q)./(e(q)-g(q));
bb(q)=T(q)-ceq(q)./e(q)-aa(q);
ratio=nan(s,1);
valid=q & aa~=0;
ratio(valid)=-e(valid).*bb(valid)./(g(valid).*aa(valid));
valid=valid & ratio>0;
star(valid)=log(ratio(valid))./(e(valid)-g(valid));

v0=C-e.*T; v1=Cn-e.*Tn;
near=find(equal & v0.*v1<0);
if ~isempty(near)
    low=zeros(numel(near),1); high=h+low;
    for it=1:42
        mid=(low+high)/2;
        [egm,eem,pgm,hm,jm]=fsmpc.transition_coefficients(g(near),e(near),mid);
        cm=egm.*C(near)+pgm.*u(near);
        tm=eem.*T(near)+hm.*C(near)+jm.*u(near);
        vm=cm-e(near).*tm;
        left=v0(near).*vm>0;
        low(left)=mid(left); high(~left)=mid(~left);
    end
    star(near)=(low+high)/2;
end
inside=isfinite(star) & star>0 & star<h;
star(~inside)=0;
es=ones(s,1); hs=zeros(s,1); js=zeros(s,1); Ts=T;
if any(inside)
    [~,es(inside),~,hs(inside),js(inside)]= ...
        fsmpc.transition_coefficients(g(inside),e(inside),star(inside));
    Ts(inside)=es(inside).*T(inside)+hs(inside).*C(inside)+js(inside).*u(inside);
end
values=[T,Tn,Ts];
[peak,which]=max(values,[],2);
if nargout<3, return; end
atEnd=which==2; atStar=which==3;
pt=zeros(s,1); pt(atEnd)=h; pt(atStar)=star(atStar);
ep=ones(s,1); hp=zeros(s,1); jp=zeros(s,1);
ep(atEnd)=ee(atEnd); hp(atEnd)=ht(atEnd); jp(atEnd)=jt(atEnd);
ep(atStar)=es(atStar); hp(atStar)=hs(atStar); jp(atStar)=js(atStar);
m.killIntegral=integral; m.kill_C=ic; m.kill_u=iu;
m.C_C=eg; m.C_u=pg;
m.T_C=ht; m.T_T=ee; m.T_u=jt;
m.z_C=-k.*ic; m.z_z=el; m.z_u=-k.*iu;
m.z_C(absorbed)=0; m.z_z(absorbed)=0; m.z_u(absorbed)=0;
m.tumorExtinct=absorbed; m.extinctionTime=eventTime;
m.A_C=pg; m.A_u=ja;
m.peak_C=hp; m.peak_T=ep; m.peak_u=jp;
m.peakTime=pt;
end

function v=exp_integral(r,a,b)
v=exp(r.*a).*fsmpc.exp_phi(-r,b-a);
end
