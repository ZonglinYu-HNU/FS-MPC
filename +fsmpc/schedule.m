function [active,index] = schedule(cfg,H)

if nargin<2, H=cfg.horizonCycles; end
d=1:(H*cfg.calendar.cycleDays);
day=mod(d-1,cfg.calendar.cycleDays)+1;
active=day>=cfg.calendar.startDay & day<cfg.calendar.startDay+cfg.calendar.doseDays;
index=floor((d-1)/cfg.calendar.cycleDays)+1;
end
