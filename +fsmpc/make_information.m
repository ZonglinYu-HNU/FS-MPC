function info = make_information(cfg,labels)

cat=fuzzy_catalog();
r=(1/cfg.uncertainty.referenceAlpha-1)^(1/(2*cfg.uncertainty.steepness));
info.names=cat.names;
info.labels=labels;
info.center=zeros(1,4); info.left=zeros(1,4); info.right=zeros(1,4);
info.domain=zeros(4,2);
info.steepness=cfg.uncertainty.steepness;
for j=1:4
    a=cat.values{j};
    lo=max(cfg.uncertainty.positiveFloor(j),min(a(:,1)-r*a(:,2)));
    hi=max(a(:,1)+r*a(:,3));
    info.domain(j,:)=[lo,hi];
    k=find(strcmp(cat.labels,labels{j}),1);
    assert(~isempty(k),'chemo:Label','Unknown linguistic label.');
    info.center(j)=a(k,1); info.left(j)=a(k,2); info.right(j)=a(k,3);
end
info.referenceAlpha=cfg.uncertainty.referenceAlpha;
info.referenceBox=fsmpc.alpha_cut(info,info.referenceAlpha);
end

function cat = fuzzy_catalog()

cat.names = {'gamma','eta','lambda','kappa'};
cat.labels = {'Low','Medium','High'};
cat.values = {
    [0.19,0.025,0.04;0.27,0.04,0.04;0.35,0.04,0.025], ...
    [0.3,0.03,0.05;0.4,0.05,0.05;0.5,0.06,0.04], ...
    [4e-4,2e-4,3e-4;8.8e-4,2e-4,2e-4;18e-4,4e-4,2e-4], ...
    [4e-3,2.5e-3,4e-3;15e-3,4e-3,4e-3;2.7e-2,4e-3,3e-3]};
end
