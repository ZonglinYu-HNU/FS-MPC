function v = exp_phi(r,t)

shape=size(r+t);
r=r+zeros(shape); t=t+zeros(shape);
v=zeros(shape); small=abs(r.*t)<1e-6;
w=r(small).*t(small);
v(small)=t(small).*(1-w/2+w.^2/6-w.^3/24+w.^4/120);
v(~small)=-expm1(-r(~small).*t(~small))./r(~small);
end
