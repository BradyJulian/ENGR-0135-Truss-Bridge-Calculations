function plot_k_truss(F, L, H)
% PLOT_K_TRUSS  Color-codes member forces on the K-truss and shows overall dimensions.
%
%   plot_k_truss(F)        F = vector of member forces, in this exact order:
%   plot_k_truss(F, L, H)  (L = panel length, H = height; defaults 2.25, 4.5)
%
%   Order of F (41 members), same as your list:
%   AD AB BC BE CE CG CD DG EH EF HF FJ FG GJ HK HI IK IL IJ KM KN KL JL LO LN
%   MP MQ MN NO OR OQ PS PT PQ RQ RT RU SV ST TU UV
%
%   If F has 44 entries, the first three are taken as [R_Ax R_Ay R_By]
%   followed by the 41 member forces (matches "R_Ax R_Ay R_By F_AD ...").
%
%   Sign convention: positive = compression (red), negative = tension (green).
%   Dotted lines show the total length (8 panels) and total height of the bridge.

if nargin < 2, L = 2.25; end
if nargin < 3, H = 4.5;  end

F = double(F(:));
R = [];
if numel(F) == 44
    R = F(1:3);  F = F(4:end);
end

members = {'AD','AB','BC','BE','CE','CG','CD','DG','EH','EF','HF','FJ','FG','GJ', ...
           'HK','HI','IK','IL','IJ','KM','KN','KL','JL','LO','LN','MP','MQ','MN', ...
           'NO','OR','OQ','PS','PT','PQ','RQ','RT','RU','SV','ST','TU','UV'};
assert(numel(F) == numel(members), 'F must have 41 member forces (or 44 incl. reactions).');

% Node coordinates (A..V)
nodeNames = 'ABCDEFGHIJKLMNOPQRSTUV';
xs = [0 1 1 1  2 2 2  3 3 3  4 4  5 5 5  6 6 6  7 7 7  8];
ys = [0 1 .5 0  1 .5 0  1 .5 0  1 0  1 .5 0  1 .5 0  1 .5 0  0];
X = xs*L;  Y = ys*H;

figure('Color','w','Position',[50 100 1300 560]); hold on; axis equal; axis off;
tol  = 1e-6;
Fmax = max(abs(F));  if Fmax == 0, Fmax = 1; end
red = [0.85 0.1 0.1];  grn = [0.1 0.6 0.2];  gry = [0.5 0.5 0.5];

for m = 1:numel(members)
    i = find(nodeNames == members{m}(1));
    j = find(nodeNames == members{m}(2));
    if F(m) > tol,       col = red;
    elseif F(m) < -tol,  col = grn;
    else,                col = gry;
    end
    plot([X(i) X(j)], [Y(i) Y(j)], '-', 'Color', col, 'LineWidth', 1 + 5*abs(F(m))/Fmax);
    text((X(i)+X(j))/2, (Y(i)+Y(j))/2, sprintf('%.0f', F(m)), 'FontSize', 7, ...
         'HorizontalAlignment','center', 'BackgroundColor','w', 'Margin',0.5);
end

plot(X, Y, 'ko', 'MarkerFaceColor','k', 'MarkerSize', 5);
for n = 1:numel(nodeNames)
    dy = 0.07*H; if Y(n) == 0, dy = -dy; end   % bottom labels below, others above
    text(X(n), Y(n)+dy, nodeNames(n), 'FontWeight','bold', 'Color','b', ...
         'HorizontalAlignment','center');
end

% supports: A pin, V roller
plot(X(1),  -0.12*H, '^', 'MarkerSize', 12, 'MarkerFaceColor',[.8 .8 1], 'Color','k');
plot(X(22), -0.12*H, 'o', 'MarkerSize', 12, 'MarkerFaceColor',[.8 .8 1], 'Color','k');

% overall dimensions (dotted)
drawDimensions(X, Y, L, H);

h1 = plot(nan,nan,'-','Color',red,'LineWidth',3);
h2 = plot(nan,nan,'-','Color',grn,'LineWidth',3);
h3 = plot(nan,nan,'-','Color',gry,'LineWidth',3);
legend([h1 h2 h3], {'Compression (+)','Tension (-)','Zero force'}, ...
       'Location','southoutside','Orientation','horizontal');

if isempty(R)
    title('K-Truss Member Forces');
else
    title(sprintf('K-Truss Member Forces   |   R_{Ax}=%.0f, R_{Ay}=%.0f, R_{By}=%.0f', R));
end
end

function drawDimensions(X, Y, L, H)
% Dotted dimension lines for overall length and height (units: inches)
totL = max(X) - min(X);
totH = max(Y) - min(Y);
dg   = [0.25 0.25 0.25];
yd   = -0.32*H;          % length dimension line sits below the supports
xd   = -0.60*L;          % height dimension line sits left of the truss
tk   = 0.03*H;           % end-tick half-size

% Length
plot([0 totL], [yd yd], ':', 'Color', dg, 'LineWidth', 1.5);
plot([0 0],     [0 yd-tk], ':', 'Color', [.6 .6 .6]);
plot([totL totL],[0 yd-tk], ':', 'Color', [.6 .6 .6]);
plot([0 0],     [yd-tk yd+tk], '-', 'Color', dg, 'LineWidth', 1.5);
plot([totL totL],[yd-tk yd+tk], '-', 'Color', dg, 'LineWidth', 1.5);
text(totL/2, yd-0.07*H, sprintf('Length = %.2f in', totL), ...
     'HorizontalAlignment','center', 'Color', dg, 'FontWeight','bold');

% Height
plot([xd xd], [0 totH], ':', 'Color', dg, 'LineWidth', 1.5);
plot([xd X(2)], [totH totH], ':', 'Color', [.6 .6 .6]);   % extension to top chord
plot([xd 0],    [0 0],       ':', 'Color', [.6 .6 .6]);   % extension to bottom chord
plot([xd-0.12*L xd+0.12*L], [0 0],       '-', 'Color', dg, 'LineWidth', 1.5);
plot([xd-0.12*L xd+0.12*L], [totH totH], '-', 'Color', dg, 'LineWidth', 1.5);
text(xd-0.15*L, totH/2, sprintf('Height = %.2f in', totH), ...
     'Rotation', 90, 'HorizontalAlignment','center', 'Color', dg, 'FontWeight','bold');
end
