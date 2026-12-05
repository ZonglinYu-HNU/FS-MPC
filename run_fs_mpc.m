function [summary,outcomes,trajectories] = run_fs_mpc(study,patientIDs)
arguments
    study (1,1) string {mustBeMember(study,["S7","S14","CT84","sensitivity","alpha","calibration","distribution","language"])}
    patientIDs string = strings(0,1)
end
data=load(fullfile(fileparts(mfilename('fullpath')),'patients.mat'));
if ismember(study,["S7","S14","CT84"])
    rows=(1:numel(data.id))';
else
    rows=double(data.sensitivityRows(:));
end
if ~isempty(patientIDs)
    [found,selected]=ismember(patientIDs(:),string(data.id(rows)));
    if ~all(found) || numel(unique(selected))~=numel(selected)
        error('fsmpc:Patient','Select distinct patient IDs from the cohort for this study.');
    end
    rows=rows(selected);
end
experiments=scenarios(study,data.orthogonalDesign);
count=numel(rows)*numel(experiments);
records=cell(count,1); trajectories={};
if nargout>2, trajectories=cell(count,1); end
k=0;
for s=experiments
    cfg=fsmpc.settings(s.schedule); cfg.fs.alpha=s.alpha;
    for row=rows'
        p=fsmpc.patient(data,row,s.group,s.variant,s.codes,cfg);
        if s.schedule=="CT84"
            course=fsmpc.continuous(p,cfg);
        else
            course=fsmpc.periodic(p,cfg);
        end
        extinct=isfinite(course.extinctionTimeDays);
        tox=course.peakT/cfg.limits.Tmax>1+cfg.solver.acceptanceTolerance;
        exposure=course.state(end,4)/cfg.limits.Amax>1+cfg.solver.acceptanceTolerance;
        k=k+1;
        records{k}=struct('schedule',s.schedule,'group',s.group,'variant',s.variant, ...
            'alpha',s.alpha,'mismatchCount',nnz(s.codes),'patient',string(data.id{row}), ...
            'profile',string(data.profile{row}),'extinct',extinct,'safeExtinct',extinct && ~tox && ~exposure, ...
            'toxicityViolation',tox,'exposureViolation',exposure,'anyViolation',tox || exposure, ...
            'extinctionTimeDays',course.extinctionTimeDays,'peakT',course.peakT,'finalA',course.state(end,4), ...
            'finalLog10N',course.state(end,3)/log(10),'realizedCost',course.realizedCost, ...
            'administeredDose',course.administeredDose, ...
            'fallbackDecisions',nnz(ismember(course.solveStatus,["model_infeasible","numerical_failure"])));
        if nargout>2
            absorbed=course.time>=course.extinctionTimeDays-1e-10;
            course.state(absorbed,3)=log(cfg.model.extinction.threshold);
            course.tumorN=exp(course.state(:,3)); course.tumorN(absorbed)=0;
            trajectories{k}=course;
        end
    end
end
outcomes=struct2table(vertcat(records{:}));
keys=outcomes(:,{'schedule','group','variant'});
language=keys.group=="language";
keys.variant(language)="mismatch_"+string(outcomes.mismatchCount(language));
[group,summary]=findgroups(keys);
summary.courses=splitapply(@numel,outcomes.extinct,group);
for field=["extinct","safeExtinct","toxicityViolation","exposureViolation","anyViolation"]
    summary.(field+"Pct")=splitapply(@(v)100*mean(v),outcomes.(field),group);
end
for field=["peakT","finalA","extinctionTimeDays","administeredDose","realizedCost"]
    summary.(field+"Median")=splitapply(@(v)median(v,'omitnan'),outcomes.(field),group);
end
end

function list=scenarios(study,orthogonalDesign)
template=struct('schedule',"",'group',"",'variant',"",'alpha',0.1,'codes',zeros(1,4));
list=template([]);
if study=="CT84"
    add(study,"continuous","original_cohort",0.1,zeros(1,4));
elseif any(study==["S7","S14"])
    add(study,"main","pretreated_initials",0.1,zeros(1,4));
else
    for schedule=["S7","S14"]
        if any(study==["sensitivity","alpha"])
            for alpha=0:0.1:1
                add(schedule,"alpha",string(sprintf('alpha_%.1f',alpha)),alpha,zeros(1,4));
            end
        end
        if any(study==["sensitivity","calibration"])
            for variant=["width075","width125","center090","center110"]
                add(schedule,"calibration",variant,0.1,zeros(1,4));
            end
        end
        if any(study==["sensitivity","distribution"])
            for variant=["truncated_lognormal","uniform","scaled_beta"]
                add(schedule,"distribution",variant,0.1,zeros(1,4));
            end
        end
        if any(study==["sensitivity","language"])
            for j=1:size(orthogonalDesign,1)
                add(schedule,"language",string(sprintf('oa%02d',j)),0.1,double(orthogonalDesign(j,:)));
            end
            names=["gamma","eta","lambda","kappa"];
            for j=1:4
                for alternative=1:2
                    codes=zeros(1,4); codes(j)=alternative;
                    add(schedule,"language","single_"+names(j)+"_"+string(alternative),0.1,codes);
                end
            end
        end
    end
end

    function add(schedule,group,variant,alpha,codes)
        list(end+1)=struct('schedule',schedule,'group',group,'variant',variant,'alpha',alpha,'codes',codes);
    end
end
