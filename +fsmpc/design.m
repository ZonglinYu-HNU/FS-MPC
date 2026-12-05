function design = design(info,cfg)
box = fsmpc.alpha_cut(info,cfg.fs.alpha);
design.costP = info.center;
design.safeP = [box(1,1),box(2,1),info.center(3:4)];
design.costKernel = prediction_kernel(design.costP,cfg);
if isequal(design.costP,design.safeP)
    design.safeKernel = design.costKernel;
else
    design.safeKernel = prediction_kernel(design.safeP,cfg);
end
end

function k = prediction_kernel(p,cfg)

[active,index]=fsmpc.schedule(cfg);
H=cfg.horizonCycles; D=numel(active); S=size(p,1);
k.p=p; k.S=S; k.D=D; k.H=H;
k.active=active; k.index=index;
k.Cu=zeros(S,D,H); k.Tu=zeros(S,D,H); k.du=zeros(1,D,H);
c=zeros(S,H); t=c; a=c;
[eg,ee,pg,ht,jt,ja]=fsmpc.transition_coefficients(p(:,1),p(:,2),1);
for d=1:D
    u=zeros(1,H); u(index(d))=active(d);
    k.Cu(:,d,:)=reshape(c,[S,1,H]);
    k.Tu(:,d,:)=reshape(t,[S,1,H]);
    k.du(:,d,:)=reshape(u,[1,1,H]);
    old=c;
    c=eg.*old+pg.*u;
    t=ht.*old+ee.*t+jt.*u;
    a=a+pg.*old+ja.*u;
end
k.Au=a;
[k.Cx,k.Tx,~,k.TC]=fsmpc.transition_coefficients(p(:,1),p(:,2),0:D-1);
k.AC=fsmpc.exp_phi(p(:,1),D);
l=p(:,3);
k.initialWeight=exp(-l).*(-expm1(-l*D))./(-expm1(-l));
k.killWeight=(-expm1(-l.*(D:-1:1)))./(-expm1(-l));
k.expandedP=repmat(p,D,1);

k.tumorPowers=exp(-l.*(1:D));
k.tumorLambda=l;
[k.tumorLevels,~,k.tumorGroups]=unique(l);
k.tumorOneMinusDecay=-expm1(-l);
k.tumorGroupDecay=exp(-k.tumorLevels);
gg=k.expandedP(:,1); et=k.expandedP(:,2); ll=k.expandedP(:,3);
[eg,ee,pg,ht,jt]=fsmpc.transition_coefficients(gg,et,1);
el=exp(-ll); f1=fsmpc.exp_phi(-ll,1); f2=fsmpc.exp_phi(gg-ll,1);
k.step=struct('eg',reshape(eg,S,D),'ee',reshape(ee,S,D), ...
    'pg',reshape(pg,S,D),'ht',reshape(ht,S,D),'jt',reshape(jt,S,D), ...
    'el',reshape(el,S,D),'killC',reshape(el.*f2,S,D), ...
    'killU',reshape(el.*(f1-f2)./gg,S,D),'killBase',reshape(el.*f1,S,D));
end
