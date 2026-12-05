function plot_crossbeam(crossbeam, scaleMax)
% PLOT_CROSSBEAM  Visualizes the force, shear stress and factor of safety of a cross beam.
%
%   plot_crossbeam(crossbeam)
%   plot_crossbeam(crossbeam, scaleMax)
%
%   crossbeam : struct with fields
%                 .force  - shear force per cross beam (lbf)
%                 .stress - shear stress (psi)
%                 .FoS    - shear factor of safety
%   scaleMax  : (optional) FoS value shown as full blue on the gauge/beam color
%               (default 10). Use the same value as capFOS / the largest FoS in
%               plot_k_truss_fos so the colors match between the two figures.
%
%   Color: red = FoS of 1, blue = scaleMax (straight red-to-blue blend).

if nargin < 2 || isempty(scaleMax), scaleMax = 10; end
force  = double(crossbeam.force);
stress = double(crossbeam.stress);
FoS    = double(crossbeam.FoS);
if scaleMax <= 1, scaleMax = 1 + eps; end

% Same red -> blue blend used in plot_k_truss_fos
redEnd  = [0.90 0.10 0.10];
blueEnd = [0.10 0.20 0.90];
cmap = [linspace(redEnd(1),blueEnd(1),256)', ...
        linspace(redEnd(2),blueEnd(2),256)', ...
        linspace(redEnd(3),blueEnd(3),256)'];
t   = min(max((FoS-1)/(scaleMax-1), 0), 1);
col = cmap(round(1 + t*255), :);

figure('Color','w','Position',[100 100 900 520]); hold on;

% ---- Cross beam (side view), colored by FoS ----
bw = 8;  bh = 0.8;                                  % beam width / height
rectangle('Position',[0 0 bw bh], 'FaceColor',col, 'EdgeColor','k', 'LineWidth',1.5);
plot([0.4 bw-0.4], [-0.25 -0.25], '^', 'MarkerSize',11, ...  % end supports
     'MarkerFaceColor',[.8 .8 1], 'Color','k', 'LineStyle','none');
text(bw/2, bh/2, sprintf('Shear stress = %.0f psi', stress), ...
     'HorizontalAlignment','center', 'FontWeight','bold', ...
     'BackgroundColor','w', 'EdgeColor','k', 'Margin',3);

% ---- Force arrow ----
quiver(bw/2, 3.2, 0, -2.2, 0, 'Color','k', 'LineWidth',2.5, 'MaxHeadSize',1.2);
text(bw/2, 3.4, sprintf('Force = %.1f lbf', force), ...
     'HorizontalAlignment','center', 'FontWeight','bold', 'FontSize',12);

% ---- FoS gauge ----
gy0 = -2.7;  gy1 = -2.1;
patch('XData',[0 bw bw 0], 'YData',[gy0 gy0 gy1 gy1], ...      % gradient stays inside the box
      'FaceVertexCData',[cmap(1,:); cmap(end,:); cmap(end,:); cmap(1,:)], ...
      'Faces',[1 2 3 4], 'FaceColor','interp', 'EdgeColor','none');
rectangle('Position',[0 gy0 bw gy1-gy0], 'EdgeColor','k', 'LineWidth',1);
xm = bw*t;
plot(xm, gy1+0.15, 'v', 'MarkerSize',11, 'MarkerFaceColor','k', 'Color','k');
text(xm, gy1+0.55, sprintf('FoS = %.2f', FoS), ...
     'HorizontalAlignment','center', 'FontWeight','bold', 'FontSize',12);
text(0,  gy0-0.25, '1', 'HorizontalAlignment','center', 'VerticalAlignment','top');
if FoS > scaleMax
    maxLbl = sprintf('%g+', scaleMax);
else
    maxLbl = sprintf('%g', scaleMax);
end
text(bw, gy0-0.25, maxLbl, 'HorizontalAlignment','center', 'VerticalAlignment','top');
text(bw/2, gy0-0.25, 'Factor of Safety', 'HorizontalAlignment','center', ...
     'VerticalAlignment','top');

axis equal; axis off;
xlim([-0.5 bw+0.5]);  ylim([-3.6 4.6]);               % room for title and labels
title('Cross Beam: Force, Shear Stress and Factor of Safety', 'Color','k');
set(findall(gca,'Type','text'), 'Color','k');         % all text black
end
