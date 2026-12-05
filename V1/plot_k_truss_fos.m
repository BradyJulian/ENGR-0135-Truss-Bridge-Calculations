function plot_k_truss_fos(member_FOS, F, L, H, capFOS)
% PLOT_K_TRUSS_FOS  Gradient-colors each truss member by its governing factor of safety.
%
%   plot_k_truss_fos(member_FOS)
%   plot_k_truss_fos(member_FOS, F, L, H, capFOS)
%
%   member_FOS : 3 x 44 (reactions first) or 3 x 41 matrix. Rows are
%                1 = normal, 2 = shear, 3 = bearing.
%   F          : (optional) force vector, 41 or 44 entries, same order as plot_k_truss.
%                Used to (a) ignore zero-force members and (b) label the normal-
%                stress type as tension/compression. Pass [] to skip.
%   L, H       : panel length and height (defaults 2.25, 4.5).
%   capFOS     : (optional) upper limit of the color scale, so a few very lightly
%                loaded members don't wash out the gradient. Default = no cap.
%
%   Color: red = FOS near 1, blue = largest FOS in the truss.
%   Each member is labelled with its governing FOS and type (N = normal,
%   S = shear, B = bearing). The weakest member is outlined in black and
%   reported in the title and command window.

if nargin < 2, F = [];  end
if nargin < 3, L = 2.25; end
if nargin < 4, H = 4.5;  end
if nargin < 5 || isempty(capFOS), capFOS = inf; end

members = {'AD','AB','BC','BE','CE','CG','CD','DG','EH','EF','HF','FJ','FG','GJ', ...
           'HK','HI','IK','IL','IJ','KM','KN','KL','JL','LO','LN','MP','MQ','MN', ...
           'NO','OR','OQ','PS','PT','PQ','RQ','RT','RU','SV','ST','TU','UV'};
nM = numel(members);

FOS = double(member_FOS);
if size(FOS,2) == 44, FOS = FOS(:,4:end); end        % drop reaction columns
assert(size(FOS,1) == 3 && size(FOS,2) == nM, ...
    'member_FOS must be 3x44 (incl. reactions) or 3x41.');

Fm = [];
if ~isempty(F)
    Fm = double(F(:))';
    if numel(Fm) == 44, Fm = Fm(4:end); end
    assert(numel(Fm) == nM, 'F must have 41 or 44 entries.');
    FOS(:, abs(Fm) < 1e-6) = inf;                    % zero-force members: no FOS
end
FOS(isnan(FOS)) = inf;

% Governing (minimum) FOS for each member and which type governs
[govFOS, typeIdx] = min(FOS, [], 1);
typeNames  = {'Normal','Shear','Bearing'};
typeLetter = 'NSB';
active = isfinite(govFOS);
assert(any(active), 'No finite factors of safety found.');

[wFOS, k] = min(govFOS(active));
idxActive = find(active);
w = idxActive(k);                                     % weakest member index
wType = typeNames{typeIdx(w)};
if typeIdx(w) == 1 && ~isempty(Fm)
    if Fm(w) > 0, wType = 'Normal (compression)'; else, wType = 'Normal (tension)'; end
end

maxFOS = min(max(govFOS(active)), capFOS);
if maxFOS <= 1, maxFOS = 1 + eps; end

fprintf('\nWeakest member: %s\n  Governing type : %s\n  Factor of safety: %.3f\n', ...
        members{w}, wType, wFOS);
fprintf('Largest FOS (color scale max): %.3f\n\n', maxFOS);

% Geometry
nodeNames = 'ABCDEFGHIJKLMNOPQRSTUV';
xs = [0 1 1 1  2 2 2  3 3 3  4 4  5 5 5  6 6 6  7 7 7  8];
ys = [0 1 .5 0  1 .5 0  1 .5 0  1 0  1 .5 0  1 .5 0  1 .5 0  0];
X = xs*L;  Y = ys*H;

redEnd  = [0.90 0.10 0.10];                           % FOS = 1
blueEnd = [0.10 0.20 0.90];                           % FOS = max
cmap = [linspace(redEnd(1),blueEnd(1),256)', ...      % straight red -> blue blend
        linspace(redEnd(2),blueEnd(2),256)', ...
        linspace(redEnd(3),blueEnd(3),256)'];

figure('Color','w','Position',[50 100 1400 580]); hold on; axis equal; axis off;

% Weakest-member outline first (so it sits underneath its colored line)
iw = find(nodeNames == members{w}(1));  jw = find(nodeNames == members{w}(2));
plot([X(iw) X(jw)], [Y(iw) Y(jw)], '-', 'Color','k', 'LineWidth', 9);

for m = 1:nM
    i = find(nodeNames == members{m}(1));
    j = find(nodeNames == members{m}(2));
    if active(m)
        t   = min(max((govFOS(m)-1)/(maxFOS-1), 0), 1);
        col = cmap(round(1 + t*255), :);
        plot([X(i) X(j)], [Y(i) Y(j)], '-', 'Color', col, 'LineWidth', 5);
        lbl = sprintf('%.2f %s', govFOS(m), typeLetter(typeIdx(m)));
    else
        plot([X(i) X(j)], [Y(i) Y(j)], '--', 'Color', [.6 .6 .6], 'LineWidth', 2);
        lbl = '--';
    end
    text((X(i)+X(j))/2, (Y(i)+Y(j))/2, lbl, 'FontSize', 7, ...
         'HorizontalAlignment','center', 'BackgroundColor','w', 'Margin',0.5);
end

plot(X, Y, 'ko', 'MarkerFaceColor','k', 'MarkerSize', 5);
plot(X(1),  -0.12*H, '^', 'MarkerSize', 12, 'MarkerFaceColor',[.8 .8 1], 'Color','k');
plot(X(22), -0.12*H, 'o', 'MarkerSize', 12, 'MarkerFaceColor',[.8 .8 1], 'Color','k');

drawDimensions(X, Y, L, H);

colormap(gca, cmap);
caxis([1 maxFOS]);
cb = colorbar('Location','eastoutside');
cb.Label.String = 'Factor of Safety (governing)';

title(sprintf('Weakest: member %s  |  %s  |  FOS = %.2f      (labels: FOS and N/S/B = normal/shear/bearing)', ...
      members{w}, wType, wFOS));
% ---- Joint labels (yellow) ----
labelColor = [1 0.85 0];       % letter color
for n = 1:numel(nodeNames)
    dy = 0.07*H; if Y(n) == 0, dy = -dy; end
    text(X(n), Y(n)+dy, nodeNames(n), 'FontWeight','bold', ...
         'Color',labelColor, 'HorizontalAlignment','center');
end
end

function drawDimensions(X, Y, L, H)
totL = max(X) - min(X);
totH = max(Y) - min(Y);
dg   = [0.25 0.25 0.25];
yd   = -0.32*H;
xd   = -0.60*L;
tk   = 0.03*H;
plot([0 totL], [yd yd], ':', 'Color', dg, 'LineWidth', 1.5);
plot([0 0],     [0 yd-tk], ':', 'Color', [.6 .6 .6]);
plot([totL totL],[0 yd-tk], ':', 'Color', [.6 .6 .6]);
plot([0 0],     [yd-tk yd+tk], '-', 'Color', dg, 'LineWidth', 1.5);
plot([totL totL],[yd-tk yd+tk], '-', 'Color', dg, 'LineWidth', 1.5);
text(totL/2, yd-0.07*H, sprintf('Length = %.2f in', totL), ...
     'HorizontalAlignment','center', 'Color', dg, 'FontWeight','bold');
plot([xd xd], [0 totH], ':', 'Color', dg, 'LineWidth', 1.5);
plot([xd X(2)], [totH totH], ':', 'Color', [.6 .6 .6]);
plot([xd 0],    [0 0],       ':', 'Color', [.6 .6 .6]);
plot([xd-0.12*L xd+0.12*L], [0 0],       '-', 'Color', dg, 'LineWidth', 1.5);
plot([xd-0.12*L xd+0.12*L], [totH totH], '-', 'Color', dg, 'LineWidth', 1.5);
text(xd-0.15*L, totH/2, sprintf('Height = %.2f in', totH), ...
     'Rotation', 90, 'HorizontalAlignment','center', 'Color', dg, 'FontWeight','bold');
end
