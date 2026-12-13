function [g,centerOnly,points,quality] = fitRings(points,L,seed)
% Share the beam intersection and detector inclination across scans. Fit an
% independent radius per scan and band. No d-spacing or phase is imposed.
train = points.fitScan;
p = points(train,:);
g = refine(p,[seed 0 0],L,4);
centerOnly = refine(p,[seed 0 0],L,2);
group = findgroups(points.scan,points.band);
[~,id] = unique(group);
quality = points(id,{'scan','fitScan','band'});
quality.sectors = accumarray(group,1);
models = {[1024.5 1024.5 0 0],centerOnly,g};
names = {'midpoint','centerOnly','corrected'};
for j=1:3
    r = ringRadius(points.column_px,points.row_px,models{j},L);
    radii = accumarray(group,r,[],@mean);
    residual = r-radii(group);
    points.([names{j} '_error_px']) = residual;
    quality.([names{j} '_rms_px']) = sqrt(accumarray(group,residual.^2,[],@mean));
end
quality.radius_px = radii;
points.radius_px = r;
end

function g = refine(p,g,L,n)
% Robust Gauss-Newton. Weighted centering eliminates nuisance radii.
group = findgroups(p.scan,p.band);
assert(max(group)>3,'Insufficient rings for calibration');
radii = @(params) ringRadius(p.column_px,p.row_px,params,L);
w = ones(height(p),1);
for it = 1:30
    r = radii(g);
    J = zeros(numel(r),n);
    step = [1e-4 1e-4 1e-7 1e-7];
    for k=1:n
        trial = g;
        trial(k) = g(k)+step(k);
        J(:,k) = (radii(trial)-r)/step(k);
    end
    sw = accumarray(group,w);
    A = [J r];
    for k=1:n+1
        mu = accumarray(group,w.*A(:,k))./sw;
        A(:,k) = A(:,k)-mu(group);
    end
    weighted = sqrt(w).*A;
    delta = -(weighted(:,1:n)\weighted(:,end));
    g(1:n) = g(1:n)+delta';
    assert(norm(g(3:4))<0.1 && norm(g(1:2)-[1030 994])<10, ...
        'Unexpected geometry. Review peak windows and center seed.');
    err = A(:,end)+A(:,1:n)*delta;
    w = 1./(1+(err/0.65).^2);
    if it>3 && norm(delta)<1e-8, break; end
end
end
