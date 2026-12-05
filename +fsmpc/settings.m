function cfg = settings(schedule)
switch upper(string(schedule))
    case "S7"
        cycleDays=7; doseDays=1; cycles=12;
    case "S14"
        cycleDays=14; doseDays=2; cycles=12;
    case "CT84"
        cycleDays=1; doseDays=1; cycles=84;
    otherwise
        error('fsmpc:Schedule','Unknown schedule %s.',schedule);
end
cfg.calendar=struct('cycleDays',cycleDays,'doseDays',doseDays,'startDay',1,'nCycles',cycles);
cfg.horizonCycles=5;
cfg.outputStep=0.25;
cfg.prediction.terminalPolicy='fixed_rolling';
cfg.model=struct('theta',1e12,'Cth',5, ...
    'extinction',struct('enabled',true,'threshold',1,'stopDosing',true));
cfg.objective=struct('Q',100,'R',0.5);
cfg.limits=struct('umax',75,'Tmax',100,'Amax',4100);
cfg.fs=struct('alpha',0.10,'predictionExtinctionThreshold',0.9);
cfg.uncertainty=struct('referenceAlpha',0.01,'steepness',2,'positiveFloor',[0.01,0.1,5e-5,3e-4]);
cfg.solver=struct('maxIterations',150,'maxFunctionEvaluations',4000, ...
    'constraintTolerance',1e-8,'optimalityTolerance',1e-8,'stepTolerance',1e-10, ...
    'startFractions',[10,20,30,40,50]/75,'fastStart',true, ...
    'fastStartFractions',[0.4,0.6,0.8],'acceptanceTolerance',5e-8);
end
