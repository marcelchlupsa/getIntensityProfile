function plotDistanceReference(output)
% Overlay predicted BCC positions on the calibrated radial profile.
arguments
    output (1,1) string = "results"
end
c = load(fullfile(output,'calibration.mat'),'reference','geometry');
rt = c.reference(c.reference.scan==94,:);
p = readtable(fullfile(output,'profiles','dark_after_000094.edf.ge5.csv'));
fig = figure('Visible','off','Theme','light','Color','w','Position',[10 20 1140 650]);
guard = onCleanup(@() close(fig));
t = tiledlayout(fig,2,3,'Padding','compact','TileSpacing','compact');
title(t,'Scan 94   /   Room-temperature BCC ring positions','FontSize',17);
subtitle(t,sprintf('a = %.3f Å     |     %.3f keV     |     Measured minus predicted radius shown in pixels', ...
    rt.referenceA_A(1),c.geometry.energy_keV));
for j=1:height(rt)
    ax = nexttile(t);
    x0 = 1000*rt.pxPerMm(j);
    x1 = rt.expectedRadius_px(j);
    use = p.radius_px>=min(x0,x1)-6 & p.radius_px<=max(x0,x1)+7;
    plot(ax,p.radius_px(use),p.net_mean_ADU(use),'.-','Color',[.02 .31 .55], ...
        'LineWidth',1.6,'MarkerSize',9);
    xline(ax,x0,'--','Color',[.74 .34 .10],'LineWidth',1.6);
    xline(ax,x1,':','Color',[0 .48 .31],'LineWidth',2);
    xlim(ax,[min(x0,x1)-5 max(x0,x1)+6]);
    ylim(ax,[0 1.12*max(p.net_mean_ADU(use))]);
    grid(ax,'on'); ax.GridAlpha = .1;
    title(ax,sprintf('(%s)     %+.2f px',rt.hkl(j),rt.positionError_px(j)));
end
xlabel(t,'Corrected detector radius (px)');
ylabel(t,'Net mean intensity (ADU)');
key = legend(ax,{'Measured intensity','Expected at 1000 mm', ...
    sprintf('Expected at %.2f mm',c.geometry.distance_mm)}, ...
    'Orientation','horizontal','Box','off');
key.Layout.Tile = 'south';
exportgraphics(fig,fullfile(output,'distance_reference.png'),'Resolution',145);
end
