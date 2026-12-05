function box = alpha_cut(info,alpha)

assert(isscalar(alpha) && alpha>=0 && alpha<=1,'chemo:Alpha','Invalid alpha.');
assert(all(info.left>0 & info.right>0),'chemo:Width','Widths must be positive.');
assert(all(info.center'>info.domain(:,1) & info.center'<info.domain(:,2)),'chemo:Center','Centers must lie inside domains.');
if alpha==0
    box=info.domain; return
end
r=(1/alpha-1)^(1/(2*info.steepness));
box=[max(info.domain(:,1),info.center'-r*info.left'), ...
     min(info.domain(:,2),info.center'+r*info.right')];
end
