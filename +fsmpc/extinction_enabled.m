function [enabled,floorZ] = extinction_enabled(model)

enabled=isfield(model,'extinction') && model.extinction.enabled;
floorZ=0;
if enabled, floorZ=log(model.extinction.threshold); end
end
