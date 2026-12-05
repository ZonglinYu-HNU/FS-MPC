function p = patient(data,row,group,variant,codes,cfg)
labelNames={'Low','Medium','High'};
labels=double(data.labels(row,:));
for j=find(codes~=0)
    alternatives=find((1:3)~=labels(j));
    labels(j)=alternatives(codes(j));
end
p.info=fsmpc.make_information(cfg,labelNames(labels));
p.trueP=data.parameters(row,:);
p.x0=data.untreatedInitial(row,:)';
switch group
    case "main"
        p.x0=data.periodicInitial(row,:)';
    case "continuous"
        p.trueP=data.continuousParameters(row,:);
        p.x0=data.continuousInitial(row,:)';
    case "calibration"
        switch variant
            case "width075"
                p.info.left=0.75*p.info.left; p.info.right=0.75*p.info.right;
            case "width125"
                p.info.left=1.25*p.info.left; p.info.right=1.25*p.info.right;
            case "center090"
                p.info.center=0.9*p.info.center;
            case "center110"
                p.info.center=1.1*p.info.center;
        end
        p.info.referenceBox=fsmpc.alpha_cut(p.info,p.info.referenceAlpha);
    case "distribution"
        lo=p.info.referenceBox(:,1)'; hi=p.info.referenceBox(:,2)';
        u=data.quantiles(row,:);
        switch variant
            case "uniform"
                p.trueP=lo+(hi-lo).*u;
            case "scaled_beta"
                p.trueP=lo+(hi-lo).*sin(pi*u/2).^2;
            case "truncated_lognormal"
                mu=log(p.info.center); sigma=sqrt(log(1+0.2^2));
                phi=@(v)0.5*(1+erf(v/sqrt(2)));
                lower=phi((log(lo)-mu)/sigma); upper=phi((log(hi)-mu)/sigma);
                p.trueP=exp(mu+sigma*sqrt(2).*erfinv(2*(lower+(upper-lower).*u)-1));
        end
end
end
