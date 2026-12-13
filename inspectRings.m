function points = inspectRings(img,seed)
% Local search windows from a preview of this series. A separate maximum is
% located for each scan, to avoid constraining changes of lattice spacing.
bands = [274 281; 407 417; 418 428; 471 483; 589 608; 669 685; ...
    723 745; 786 803; 822 838; 842 862; 945 965; 1070 1090; ...
    1123 1150; 1175 1190; 1250 1265];
ns = 72;
rays = 96;
phi = ((0:ns*rays-1)+0.5)*2*pi/(ns*rays);
az = ((0:ns-1)'+0.5)*2*pi/ns;
F = griddedInterpolant(img,'linear','none');
out = zeros(0,4);
for j = 1:size(bands,1)
    r = (bands(j,1)-6:0.25:bands(j,2)+6)';
    z = F(seed(2)+r*sin(phi),seed(1)+r*cos(phi));
    z = reshape(z,numel(r),rays,ns);
    z = reshape(mean(z,2,'omitnan'),numel(r),[]);
    z = smoothdata(z,1,'gaussian',7);
    p = mean(z,2,'omitnan');
    candidates = find(islocalmax(p) & r>=bands(j,1) & r<=bands(j,2));
    if isempty(candidates), continue; end
    [~,idx] = max(p(candidates));
    k = candidates(idx);
    span = k+(-20:20);
    height = p(k)-mean(p(span([1:4 end-3:end])));
    if height < max(0.09,0.045*abs(p(k))), continue; end
    % Reject peaks at search boundaries, missing sectors and weak arcs.
    q = z(span,:);
    [v,m] = max(q,[],1);
    amp = v-mean(q([1:4 end-3:end],:),1);
    keep = find(m>2 & m<size(q,1)-1 & amp>max(0.10,0.12*height));
    if numel(keep)<12, continue; end
    ii = sub2ind(size(q),m(keep),keep);
    frac = 0.5*(q(ii-1)-q(ii+1))./(q(ii-1)-2*q(ii)+q(ii+1));
    rr = r(span(m(keep))) + 0.25*frac(:);
    theta = az(keep);
    out = [out; repmat(j,numel(keep),1),rad2deg(theta), ...
        seed(1)+rr.*cos(theta),seed(2)+rr.*sin(theta)]; %#ok<AGROW>
end
points = array2table(out(all(isfinite(out),2),:), ...
    'VariableNames',{'band','azimuth_deg','column_px','row_px'});
end
