function phaseCheck(output,quality,summary,profiles,geometry)
% Approximate cubic indexing of the well-exposed series. Evaluate distance
% separately for each phase without holding either lattice parameter fixed.
indexed = referenceRings(quality(quality.scan>=103,:),geometry.energy_keV,geometry.pitch_mm);
% Room-temperature radii are references only. Do not force heated peaks
% onto those positions or interpret their displacement as detector motion.
indexed.roomTempRadius_px = geometry.distance_mm*indexed.pxPerMm;
indexed.shiftFromRoomTemp_px = indexed.radius_px-indexed.roomTempRadius_px;
indexed.modelRadius_px = nan(height(indexed),1);
rows = table;
for scan=103:126
    for phase=["BCC","FCC"]
        keep = indexed.scan==scan & indexed.phase==phase;
        a = indexed(keep,:);
        if height(a)<4, continue; end
        s = sqrt(a.sumSquares);
        r = a.radius_px;
        % Fit sin(theta)/sqrt(h^2+k^2+l^2) = lambda/(2a) at each trial L.
        bestK = @(L) s\sin(atan(r/L)/2);
        predict = @(L) L*tan(2*asin(bestK(L)*s));
        Lfit = fminbnd(@(L) sum((r-predict(L)).^2),4000,6000);
        indexed.modelRadius_px(keep) = predict(Lfit);
        row = table(scan,phase,height(a),Lfit*geometry.pitch_mm, ...
            sqrt(mean((r-predict(Lfit)).^2)), ...
            'VariableNames',{'scan','phase','rings','distanceCheck_mm','rms_px'});
        rows = [rows;row]; %#ok<AGROW>
    end
end
writetable(rows,fullfile(output,'distance_check.csv'));
writetable(indexed,fullfile(output,'indexed_rings.csv'));

% Isolated rings only. Exclude the neighboring 111/110 doublet. Estimate
% local linear backgrounds and integrate signed excess intensity in +/-5 px.
bands = [5 7 10 4 6 8];
areas = table;
for scan=103:126
    i = find(summary.scan==scan);
    a = readtable(fullfile(output,'profiles',summary.file(i)+".csv"));
    for j=bands
        pk = indexed(indexed.scan==scan & indexed.band==j,:);
        if isempty(pk), continue; end
        dx = a.radius_px-pk.radius_px;
        side = abs(dx)>=7 & abs(dx)<=10;
        inside = abs(dx)<=5;
        base = polyfit(dx(side),profiles(side,i),1);
        area = sum(profiles(inside,i)-polyval(base,dx(inside)));
        clipped = sum(a.pixelsAtCeiling(inside));
        areas = [areas;table(scan,pk.phase,pk.hkl,pk.radius_px,area,clipped, ...
            'VariableNames',{'scan','phase','hkl','radius_px','area_ADU_px','pixelsAtCeiling'})]; %#ok<AGROW>
    end
end
writetable(areas,fullfile(output,'peak_areas.csv'));
fig = figure('Visible','off','Theme','light','Color','w','Position',[10 20 1100 740]);
guard = onCleanup(@() close(fig));
t = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
title(t,'BCC and FCC reflections in the high-signal scans','FontSize',17);
subtitle(t,'Room-temperature references  /  BCC 2.947 Å and FCC 3.69 Å   |   Labels follow measured scan 103 peaks');
colors = [.02 .31 .55; .81 .29 .08; .02 .49 .36];
ax = nexttile(t,[1 2]);
hold(ax,'on');
for i=[103 125]
    plot(ax,0:size(profiles,1)-1,profiles(:,summary.scan==i),'LineWidth',1.5);
end
xlim(ax,[450 875]);
ylim(ax,[0 275]);
for j=bands
    pk = indexed(indexed.scan==103 & indexed.band==j,:);
    if isempty(pk), continue; end
    xline(ax,pk.radius_px,':','Color',[.5 .55 .6],'HandleVisibility','off');
    text(ax,pk.radius_px,246,pk.phase+newline+pk.hkl,'HorizontalAlignment','center', ...
        'BackgroundColor','w','FontWeight','bold','FontSize',10);
end
legend(ax,{'Scan 103','Scan 125'},'Location','northeastoutside','Box','off');
ylabel(ax,'Net mean (ADU)'); xlabel(ax,'Corrected radius (px)'); grid(ax,'on');
for phase=["BCC","FCC"]
    ax = nexttile(t);
    hold(ax,'on');
    a = areas(areas.phase==phase,:);
    labels = unique(a.hkl,'stable');
    for k=1:numel(labels)
        b = a(a.hkl==labels(k),:);
        plot(ax,b.scan,b.area_ADU_px,'o-','MarkerSize',4,'Color',colors(k,:), ...
            'DisplayName',labels(k),'LineWidth',1.3);
    end
    xlim(ax,[102 127]); xticks(ax,[103 108 113 118 123 126]);
    ylim(ax,[0 1.1*max(a.area_ADU_px)]); grid(ax,'on');
    ylabel(ax,'Local peak area (ADU × px)');
    xlabel(ax,'Scan number');
    title(ax,phase+" reflections");
    legend(ax,'Location','best','Box','off');
end
exportgraphics(fig,fullfile(output,'phase_trends.png'),'Resolution',145);

% Compare early and late data without assuming identical incident flux.
% Scale both reflections in a scan together and show scan numbers explicitly.
clf(fig);
t = tiledlayout(fig,1,2,'Padding','compact','TileSpacing','compact');
title(t,'Changes in the FCC and BCC (200) peaks','FontSize',17);
subtitle(t,'Each trace is scaled to its taller peak after subtracting the median in the displayed window');
for scans={[94 96:102],[103 106 110 111 115 120 125 126]}
    ax = nexttile(t);
    hold(ax,'on');
    if scans{1}(1)==94
        title(ax,'Quenched BCC and emergence of FCC');
    else
        title(ax,'FCC weakens as the solvus is approached');
    end
    x = (460:625)';
    for j=1:8
        y = profiles(x+1,summary.scan==scans{1}(j));
        y = y-median(y);
        y = y/max(y);
        plot(ax,x,j+0.77*y,'Color',colors(1,:),'LineWidth',1.3);
    end
    text(ax,476,8.98,'FCC (200)','HorizontalAlignment','center','FontWeight','bold');
    text(ax,598,8.98,'BCC (200)','HorizontalAlignment','center','FontWeight','bold');
    xlim(ax,[460 625]); ylim(ax,[.75 9.25]);
    yticks(ax,1:8); yticklabels(ax,string(scans{1}));
    xlabel(ax,'Corrected radius (px)'); ylabel(ax,'Scan number');
    grid(ax,'on'); ax.GridAlpha = 0.12;
end
exportgraphics(fig,fullfile(output,'compare_200.png'),'Resolution',145);
end
