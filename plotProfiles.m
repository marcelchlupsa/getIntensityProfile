function plotProfiles(output,summary,profiles,geometry,points,quality)
folder = fullfile(output,'profiles');
fig = figure('Visible','off','Theme','light','Color','w','Position',[30 50 1120 670], ...
    'DefaultAxesFontName','Arial','DefaultAxesFontSize',11, ...
    'DefaultAxesColor',[1 1 1],'DefaultAxesXColor',[.14 .2 .29], ...
    'DefaultAxesYColor',[.14 .2 .29],'DefaultTextColor',[.09 .16 .25]);
guard = onCleanup(@() close(fig));
blue = [0.02 .31 .55];
green = [0 .46 .39];
red = [.82 .29 .10];
r = (0:size(profiles,1)-1)';
for i=1:height(summary)
    clf(fig);
    t = tiledlayout(fig,2,1,'Padding','compact','TileSpacing','compact');
    a = readtable(fullfile(folder,summary.file(i)+".csv"));
    title(t,sprintf('Scan %06d   /   Radial intensity',summary.scan(i)),'FontSize',18);
    ax = nexttile(t);
    if i==1
        subtitle(t,'Dark reference   |   10 frames   |   Detector signal before subtraction');
        plot(ax,r,a.raw_mean_ADU,'Color',blue,'LineWidth',1.3);
        ylabel(ax,'Raw mean (ADU)');
    else
        subtitle(t,sprintf('Mean of %d frames   |   Dark 000093 subtracted   |   %d pixels reached 16349 ADU', ...
            summary.frames(i),summary.pixelsAtCeiling(i)));
        y = profiles(:,i);
        plot(ax,r,y,'Color',blue,'LineWidth',1.1);
        hold(ax,'on');
        c = a.pixelsAtCeiling>0;
        if any(c)
            scatter(ax,r(c),y(c),10,red,'filled');
            legend(ax,{'Mean intensity','Bin with possible clipping'},'Box','off','Location','northeast');
        end
        ylabel(ax,'Net mean (ADU)');
    end
    formatRadius(ax);
    ax = nexttile(t);
    if i==1 || summary.sectorPeaks(i)==0
        plot(ax,r,a.pixels,'Color',green,'LineWidth',1.2);
        ylabel(ax,'Valid pixels per bin');
    else
        % Linear detail of weak peaks. Values above the limit are cropped.
        plot(ax,r,y,'Color',green,'LineWidth',1.1);
        upper = max(0.5,0.13*max(y));
        ylim(ax,[min(0,min(y)) upper]);
        title(ax,'Weak peaks and background  /  expanded vertical scale','FontSize',12);
        ylabel(ax,'Net mean (ADU)');
    end
    formatRadius(ax);
    xlabel(ax,sprintf('Corrected radius (pixels)     /     %.3f mm per pixel     /     1-pixel bins',geometry.pitch_mm));
    exportgraphics(fig,fullfile(folder,summary.file(i)+".png"),'Resolution',125);
end

clf(fig);
t = tiledlayout(fig,1,1,'Padding','compact');
ax = nexttile(t);
% Keep the same intensity scale across scans, including the dark-like scan.
im = imagesc(ax,r,summary.scan(2:end),asinh(profiles(:,2:end)'/0.25));
set(im,'AlphaData',isfinite(im.CData));
set(ax,'YDir','normal','YTick',94:2:126,'TickDir','out');
colormap(ax,turbo(256));
v = [0 .25 1 3 10 30 100 300 600];
clim(ax,[0 asinh(v(end)/.25)]);
cb = colorbar(ax);
cb.Ticks = asinh(v/.25);
cb.TickLabels = string(v);
cb.Label.String = 'Net mean (ADU, asinh scale)';
xlim(ax,[225 1465]);
xlabel(ax,'Corrected radius (pixels)');
ylabel(ax,'Scan number');
title(t,'Radial intensity across the scan series','FontSize',18);
subtitle(t,'Omega-averaged profiles   |   Dark 000093 subtracted   |   Negative values shown at zero');
exportgraphics(fig,fullfile(output,'overview.png'),'Resolution',150);

clf(fig);
t = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
p = points(~points.fitScan,:);
title(t,'Detector geometry check','FontSize',18);
subtitle(t,sprintf('Held-out scans   |   %d sector peaks   |   Distance %.2f mm',height(p),geometry.distance_mm));
ax = nexttile(t,[1 2]);
one = p(p.scan==106 & p.band==12,:);
plot(ax,one.azimuth_deg,one.centerOnly_error_px,'o','Color',red,'MarkerSize',5);
hold(ax,'on');
plot(ax,one.azimuth_deg,one.corrected_error_px,'.','Color',blue,'MarkerSize',13);
yline(ax,0,'Color',[.45 .5 .55],'HandleVisibility','off');
xlim(ax,[0 360]); grid(ax,'on');
xticks(ax,0:45:360);
ylabel(ax,'Radius minus ring mean (px)');
xlabel(ax,'Detector azimuth (degrees clockwise from right)');
title(ax,sprintf('Scan 000106   /   Ring near %.0f px',mean(one.radius_px)));
legend(ax,{'Center only','Center and tilt'},'Location','northeastoutside','Box','off');
ax = nexttile(t);
h = quality(~quality.fitScan,:);
scatter(ax,h.radius_px,h.centerOnly_rms_px,12,red,'filled','MarkerFaceAlpha',.5);
hold(ax,'on');
scatter(ax,h.radius_px,h.corrected_rms_px,12,blue,'filled','MarkerFaceAlpha',.5);
title(ax,'Scatter within individual rings');
xlabel(ax,'Mean ring radius (px)'); ylabel(ax,'RMS (px)'); grid(ax,'on');
ax = nexttile(t);
b = summary(ismember(summary.scan,unique(p.scan)),:);
plot(ax,b.scan,b.centerOnlyRMS_px,'o','Color',red,'MarkerSize',5);
hold(ax,'on'); plot(ax,b.scan,b.correctedRMS_px,'.','Color',blue,'MarkerSize',13);
grid(ax,'on'); xlabel(ax,'Scan number'); ylabel(ax,'RMS (px)');
title(ax,sprintf('Overall RMS   /   %.3f to %.3f px',sqrt(mean(p.centerOnly_error_px.^2)),sqrt(mean(p.corrected_error_px.^2))));
exportgraphics(fig,fullfile(output,'geometry_check.png'),'Resolution',145);
end

function formatRadius(ax)
xlim(ax,[220 1470]);
grid(ax,'on');
ax.GridAlpha = .13;
ax.Box = 'off';
ax.TickDir = 'out';
end
