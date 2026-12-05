function snapshots = prediction_envelopes()
data=load(fullfile(fileparts(mfilename('fullpath')),'patients.mat'));
row=find(strcmp(data.id,'P001'),1); cycle=3; levels=(0:20)/20;
for schedule=["S7","S14"]
    cfg=fsmpc.settings(schedule);
    p=fsmpc.patient(data,row,"untreated","",zeros(1,4),cfg);
    course=fsmpc.periodic(p,cfg);
    x=course.cycleStart(cycle,:)'; U=course.plans(cycle,:)';
    truth=trajectory(U,x,p.trueP,cfg);
    cfg.model.extinction.threshold=cfg.fs.predictionExtinctionThreshold;
    envelopes=cell(size(levels));
    for j=1:numel(levels)
        cfg.fs.alpha=levels(j);
        envelopes{j}=prediction_envelope(p,U,x,cfg);
    end
    s=struct('schedule',schedule,'patient',"P001",'cycle',cycle,'x',x,'U',U, ...
        'alphas',levels,'envelopes',{envelopes},'physicalTruth',truth);
    if schedule=="S7", snapshots=s; else, snapshots(2)=s; end
end
end

function out = prediction_envelope(patient,U,x0,cfg)

b=fsmpc.alpha_cut(patient.info,cfg.fs.alpha); pc=patient.info.center;
p=[b(1,1),pc(2),b(3,1),b(4,2); ...
   b(1,2),pc(2),b(3,2),b(4,1); ...
   b(1,2),b(2,2),pc(3:4); ...
   b(1,1),b(2,1),pc(3:4);pc;patient.trueP];
out=trajectory(U,x0,p,cfg);
out.box=b; out.parameters=p; out.alpha=cfg.fs.alpha;
out.trueInsideCut=all(patient.trueP'>=b(:,1) & patient.trueP'<=b(:,2));
out.NLowerLog10=out.state(:,3,1)/log(10);
out.NUpperLog10=out.state(:,3,2)/log(10);
out.TLower=out.state(:,2,3); out.TUpper=out.state(:,2,4);
end

function out = trajectory(U,x0,p,cfg,h)

if nargin<5, h=cfg.outputStep; end
[active,index]=fsmpc.schedule(cfg,numel(U));
n=round(1/h); S=size(p,1); total=numel(active)*n;
x=repmat(x0(:)',S,1); states=zeros(total+1,4,S);
states(1,:,:)=reshape(x',[1,4,S]);
peaks=zeros(total,S); times=peaks;
for day=1:numel(active)
    u=active(day)*U(index(day));
    for k=1:n
        j=(day-1)*n+k;
        [x,peak,m]=fsmpc.exact_step(x,u,p,h,cfg.model);
        states(j+1,:,:)=reshape(x',[1,4,S]);
        peaks(j,:)=peak'; times(j,:)=(j-1)*h+m.peakTime';
    end
end
out.time=(0:total)'*h; out.state=states;
out.peak=peaks; out.peakTime=times;
end
