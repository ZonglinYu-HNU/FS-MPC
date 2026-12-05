function files = plot_fs_mpc(study, outputDir, data)
arguments
    study (1,1) string {mustBeMember(study,["all","periodic","CT84","prediction","sensitivity"])} = "all"
    outputDir (1,1) string = "figures"
    data (1,1) struct = struct()
end
if ~isfolder(outputDir), mkdir(outputDir); end
files=strings(0,1);
if any(study==["all","periodic"])
    if xor(isfield(data,'S7'),isfield(data,'S14'))
        error('fsmpc:Traces','Supply both S7 and S14 traces for the periodic figures.');
    end
    if ~isfield(data,'S7')
        [~,~,data.S7]=run_fs_mpc("S7");
        [~,~,data.S14]=run_fs_mpc("S14");
    end
    cohorts={data.S7,data.S14};
    assert(~isempty(data.S7) && numel(data.S7)==numel(data.S14),'The periodic cohorts must be paired.');
    files(end+1,1)=save_plot(trajectories(cohorts,["S7","S14"]),outputDir,"fig04_periodic");
    files(end+1,1)=save_plot(solve_times(cohorts),outputDir,"fig06_solver_time");
end
if any(study==["all","CT84"])
    if ~isfield(data,'CT84'), [~,~,data.CT84]=run_fs_mpc("CT84"); end
    files(end+1,1)=save_plot(trajectories({data.CT84},"CT84"),outputDir,"fig10_continuous");
end
if any(study==["all","prediction"])
    if ~isfield(data,'snapshots'), data.snapshots=prediction_envelopes(); end
    files(end+1,1)=save_plot(predictions(data.snapshots),outputDir,"fig07_prediction");
end
if any(study==["all","sensitivity"])
    for family=["distribution","alpha","language"]
        if isfield(data,'outcomes')
            rows=data.outcomes(data.outcomes.group==family,:);
        else
            [~,rows]=run_fs_mpc(family);
        end
        assert(~isempty(rows),'No outcomes supplied for %s.',family);
        switch family
            case "distribution"
                fig=distributions(rows); name="fig05_distribution";
            case "alpha"
                fig=sensitivity(rows,"alpha"); name="fig08_alpha";
            case "language"
                fig=sensitivity(rows,"mismatchCount"); name="fig09_language";
        end
        files(end+1,1)=save_plot(fig,outputDir,name);
    end
end
files=sort(files);
end

function fig=trajectories(cohorts,schedules)
periodic=numel(schedules)==2;
if periodic
    fig=canvas(9,8); layout=tiledlayout(fig,4,2,'TileSpacing','compact');
else
    fig=canvas(9,6); layout=tiledlayout(fig,2,2,'TileSpacing','compact');
end
labels=["Tumor cells","Toxicity","Exposure (10^3)","Administration rate"];
green=[0.10 0.44 0.33];
for col=1:numel(schedules)
    courses=cohorts{col}; cfg=fsmpc.settings(schedules(col));
    assert(~isempty(courses),'The cohort contains no trajectories.');
    time=courses{1}.time(:);
    assert(all(cellfun(@(r)isequal(r.time(:),time),courses)),'Patient time grids differ.');
    states=cellfun(@(r)r.state,courses,'UniformOutput',false);
    states=cat(3,states{:});
    limits=[cfg.model.extinction.threshold,cfg.limits.Tmax,cfg.limits.Amax/1000,cfg.limits.umax];
    for row=1:4
        ax=nexttile(layout,(row-1)*numel(schedules)+col); hold(ax,'on');
        x=time; xLabel="Time (days)";
        switch row
            case 1
                samples=max(exp(states(:,3,:)),limits(1)); ax.YScale='log';
            case 2
                samples=states(:,2,:);
            case 3
                samples=states(:,4,:)/1000;
            case 4
                if periodic
                    inputs=cellfun(@(r)r.plans(:,1),courses,'UniformOutput',false);
                    x=(1:cfg.calendar.nCycles)'; xLabel="Dosing cycle";
                else
                    inputs=cellfun(@(r)r.input(:),courses,'UniformOutput',false);
                end
                samples=horzcat(inputs{:});
        end
        q=sample_quantiles(reshape(samples,numel(x),[]),[.10 .50 .90]);
        if row==4
            if periodic
                x=[x-.5;x(end)+.5]; q=[q;q(end,:)];
            end
            [xs,ys]=stairs(x,q); x=xs(:,1); q=ys;
        end
        band=ribbon(ax,x,q(:,1),q(:,3),green);
        line=plot(ax,x,q(:,2),'Color',green,'LineWidth',1.7);
        bound=limit_line(ax,limits(row));
        if row==1 && col==1
            band.HandleVisibility='on'; bound.HandleVisibility='on';
            lg=legend(ax,[line band bound],{'Median','10th–90th percentiles','Limit'},'NumColumns',3);
            lg.Layout.Tile='south';
        end
        xlim(ax,[x(1) x(end)]); ylabel(ax,labels(row)); xlabel(ax,xLabel);
        if row==1, title(ax,schedules(col)); end
        if row==4 && periodic, xticks(ax,[1 3 6 9 12]); end
        if row==1
            ylim(ax,[0.7 max(10,1.2*max(q(:,3)))]);
        else
            ylim(ax,[0 1.08*max([limits(row);q(:,3)])]);
        end
    end
end
end

function fig=solve_times(cohorts)
fig=canvas(6.4,4.8); ax=axes(fig); hold(ax,'on'); ax.YScale='log';
colors=[0.13 0.40 0.59;0.67 0.32 0.12];
for j=1:2
    active=cellfun(@(r)r.solveSeconds(r.solveStatus~="extinction_stop"),cohorts{j},'UniformOutput',false);
    times=vertcat(active{:});
    assert(~isempty(times) && all(isfinite(times) & times>0),'Expected positive active solve times.');
    z=log10(times(:)); width=std(z)*numel(z)^(-1/5);
    if width>0
        grid=linspace(min(z),max(z),160)';
        density=mean(exp(-0.5*((grid-z')/width).^2),2);
        half=.32*density/max(density);
        body=fill(ax,[j-half;flipud(j+half)],10.^[grid;flipud(grid)],.78+.22*colors(j,:), ...
            'EdgeColor',colors(j,:),'LineWidth',1.1);
        if j==2, body.FaceColor='none'; body.LineStyle='--'; end
    end
    q=sample_quantiles(times(:)',[.5 .95]);
    med=plot(ax,j+[-.17 .17],[q(1) q(1)],'k-','LineWidth',1.7);
    p95=plot(ax,j,q(2),'d','Color',colors(j,:),'MarkerFaceColor','w','LineWidth',1.3);
end
xticks(ax,[1 2]); xticklabels(ax,["S7","S14"]); xlim(ax,[.45 2.55]);
ylabel(ax,'Online solve time (s)'); title(ax,'FS-MPC active solves');
legend(ax,[med p95],{'Median','95th percentile'},'Location','best');
end

function fig=distributions(rows)
fig=canvas(8,4.5); ax=axes(fig); hold(ax,'on');
shapes=["truncated_lognormal","uniform","scaled_beta"]; ids=["S7","S14"];
colors=[0.13 0.40 0.59;0.67 0.32 0.12]; handles=gobjects(1,2);
for j=1:2
    color=colors(j,:);
    for i=1:numel(shapes)
        values=rows.peakT(rows.schedule==ids(j) & rows.variant==shapes(i));
        q=sample_quantiles(values(:)',[0 .25 .50 .75 1]);
        x=i+(j-1.5)*.32; edges=x+[-.12 .12];
        plot(ax,[x x],q([1 5]),'-','Color',color);
        plot(ax,edges,[q(1) q(1)],'-','Color',color);
        plot(ax,edges,[q(5) q(5)],'-','Color',color);
        h=fill(ax,edges([1 2 2 1]),q([2 2 4 4]),.78+.22*color,'EdgeColor',color,'LineWidth',1.3);
        if j==2, h.FaceColor='w'; h.LineStyle='--'; end
        plot(ax,edges,[q(3) q(3)],'k-','LineWidth',1.6);
        handles(j)=h;
    end
end
cfg=fsmpc.settings("S7"); lim=limit_line(ax,cfg.limits.Tmax); lim.HandleVisibility='on';
xticks(ax,1:3); xticklabels(ax,["Truncated lognormal","Uniform","Beta(1/2,1/2)"]);
xlim(ax,[.5 3.5]); ylabel(ax,'Peak toxicity'); title(ax,'FS-MPC under parameter uncertainty');
legend(ax,[handles lim],{'S7','S14','Toxicity limit'},'Location','best');
end

function fig=sensitivity(rows,field)
isAlpha=field=="alpha"; colors=[.10 .44 .33;.15 .32 .55;.71 .28 .18];
styles=["-o","--s"]; ids=["S7","S14"];
if isAlpha
    fig=canvas(12,4.6); layout=tiledlayout(fig,1,3,'TileSpacing','compact');
    xLabel='Possibility tolerance \alpha';
else
    fig=canvas(7,4.5); layout=tiledlayout(fig,1,1); xLabel='Number of mismatched labels';
end
rates=nexttile(layout); hold(rates,'on'); names=["Extinction","Safe extinction","Any violation"];
if isAlpha
    safety=gobjects(1,2);
    for k=1:2, safety(k)=nexttile(layout); hold(safety(k),'on'); end
end
for j=1:2
    cohort=rows(rows.schedule==ids(j),:); x=unique(cohort.(field));
    assert(~isempty(x),'Missing sensitivity outcomes for %s.',ids(j));
    y=zeros(numel(x),3); qT=y; qA=y;
    for i=1:numel(x)
        v=cohort(cohort.(field)==x(i),:);
        y(i,:)=100*mean(v{:,{'extinct','safeExtinct','anyViolation'}},1);
        if isAlpha
            qT(i,:)=sample_quantiles(v.peakT',[.1 .5 .9]);
            qA(i,:)=sample_quantiles(v.finalA'/1000,[.1 .5 .9]);
        end
    end
    for k=1:3
        plot(rates,x,y(:,k),styles(j),'Color',colors(k,:),'LineWidth',1.5, ...
            'MarkerSize',4,'DisplayName',names(k)+" ("+ids(j)+")");
    end
    if isAlpha
        for k=1:2
            q=qT; if k==2, q=qA; end
            band=ribbon(safety(k),x,q(:,1),q(:,3),colors(j,:));
            band.FaceColor=colors(j,:); band.FaceAlpha=.14; uistack(band,'bottom');
            plot(safety(k),x,q(:,2),styles(j),'Color',colors(j,:),'LineWidth',1.5, ...
                'MarkerSize',4,'DisplayName',ids(j));
        end
    end
end
xlabel(rates,xLabel); ylabel(rates,'Treatment courses (%)'); ylim(rates,[-2 102]);
lg=legend(rates,'Location','southoutside','NumColumns',3); lg.Layout.Tile='south';
if isAlpha
    cfg=fsmpc.settings("S7");
    limit_line(safety(1),cfg.limits.Tmax); limit_line(safety(2),cfg.limits.Amax/1000);
    ylabel(safety(1),'Peak toxicity'); ylabel(safety(2),'Final exposure (10^3)');
    for k=1:2, xlabel(safety(k),xLabel); end
    legend(safety(1),'Location','best');
else
    xticks(rates,unique(rows.mismatchCount)); title(rates,'FS-MPC linguistic label mismatch');
end
end

function fig=predictions(snaps)
fig=canvas(9.5,6.5); layout=tiledlayout(fig,2,2,'TileSpacing','compact');
levels=(1:5)/10; colors=[.21 .31 .44;.84 .48 .14;.15 .61 .29;.49 .39 .72;.16 .62 .64];
for col=1:numel(snaps)
    s=snaps(col); cfg=fsmpc.settings(s.schedule);
    center=s.envelopes{find(abs(s.alphas-1)<1e-10,1)}; truth=s.physicalTruth;
    for row=1:2
        ax=nexttile(layout,(row-1)*2+col); hold(ax,'on'); h=gobjects(1,numel(levels));
        for i=1:numel(levels)
            e=s.envelopes{find(abs(s.alphas-levels(i))<1e-10,1)};
            if row==1
                low=max(cfg.fs.predictionExtinctionThreshold,10.^e.NLowerLog10);
                high=max(cfg.fs.predictionExtinctionThreshold,10.^e.NUpperLog10);
            else
                low=e.TLower; high=e.TUpper;
            end
            h(i)=ribbon(ax,e.time,low,high,colors(i,:));
        end
        if row==1
            ax.YScale='log'; n=max(exp(center.state(:,3,5)),cfg.fs.predictionExtinctionThreshold);
            t=max(exp(truth.state(:,3)),cfg.model.extinction.threshold);
            ylabel(ax,'Tumor cells'); title(ax,s.schedule);
        else
            n=center.state(:,2,5); t=truth.state(:,2);
            ylabel(ax,'Toxicity'); xlabel(ax,'Prediction time (days)'); limit_line(ax,cfg.limits.Tmax);
        end
        hc=plot(ax,center.time,n,'k-','LineWidth',1.7);
        ht=plot(ax,truth.time,t,'--','Color',[.72 .22 .25],'LineWidth',1.7);
        xlim(ax,[0 truth.time(end)]);
        if row==1 && col==1
            set(h,'HandleVisibility','on');
            lg=legend(ax,[h hc ht],[compose("\\alpha=%.1f",levels),"Center","True patient"],'NumColumns',4);
            lg.Layout.Tile='south';
        end
    end
end
end

function q=sample_quantiles(samples,p)
assert(~isempty(samples) && all(isfinite(samples),'all'),'Expected finite cohort samples.');
samples=sort(samples,2);
index=1+(size(samples,2)-1)*p; lower=floor(index);
q=samples(:,lower)+(samples(:,ceil(index))-samples(:,lower)).*(index-lower);
end

function h=ribbon(ax,x,low,high,color)
h=fill(ax,[x(:);flipud(x(:))],[low(:);flipud(high(:))],.72+.28*color, ...
    'EdgeColor','none','HandleVisibility','off');
end

function h=limit_line(ax,value)
h=yline(ax,value,'--','Color',[.76 .28 .26],'LineWidth',1,'HandleVisibility','off');
end

function fig=canvas(width,height)
fig=figure('Visible','off','Color','w','Units','inches','Position',[1 1 width height], ...
    'DefaultAxesFontName','Arial','DefaultAxesFontSize',10,'DefaultAxesBox','off', ...
    'DefaultAxesXGrid','on','DefaultAxesYGrid','on','DefaultAxesGridAlpha',.12);
end

function file=save_plot(fig,folder,stem)
cleanup=onCleanup(@()close(fig));
file=fullfile(folder,stem+".pdf");
drawnow;
exportgraphics(fig,file,'ContentType','vector','BackgroundColor','white');
end
