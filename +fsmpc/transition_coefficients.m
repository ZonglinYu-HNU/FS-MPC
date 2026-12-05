function [eg,ee,pg,ht,jt,ja] = transition_coefficients(g,e,t)

eg=exp(-g.*t); ee=exp(-e.*t);
pg=fsmpc.exp_phi(g,t);
ht=ee.*fsmpc.exp_phi(g-e,t);
jt=(fsmpc.exp_phi(e,t)-ht)./g;
ja=(t-pg)./g;
end
