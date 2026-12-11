%% Script: 2x2 SOBP depth-dose figure (analytical vs. MC) + pgfplots/TikZ export
% For protons, helium, carbon and oxygen on the slab phantom this
%   1) plots the central-axis depth dose (HongPB + every available MC engine)
%      in a 2x2 MATLAB figure, with the slabs and the target shaded, and
%   2) writes a standalone pgfplots groupplot (.tex) of the same figure,
%      plus one coordinate file per particle (via matRad_linesToTikzFile).
%
% Inputs (produced by the doseCalculation scripts):
%   analyticalEngines/<particle>_SOBPslabs_analytical_2.mat   -> ct, cst, pln, doseSOBP
%   MCengines/protons_SOBPslabs_MC_2.mat                       -> doseTopas, doseMCsquare, doseFred
%   MCengines/<ion>_SOBPslabs_MC_2.mat                         -> doseTopasIon

clear;
matRad_rc;
matRad_cfg = MatRad_Config.instance();

%% Settings
particles   = {'protons', 'helium', 'carbon', 'oxygen'};
panelLabels = {'Protons', 'Helium', 'Carbon', 'Oxygen'};   % boxed label in each panel
nPart       = numel(particles);

anaDir  = fullfile(matRad_cfg.primaryUserFolder, 'dataPaper', 'doseCalculation', 'analyticalEngines');
mcDir   = fullfile(matRad_cfg.primaryUserFolder, 'dataPaper', 'doseCalculation', 'MCengines');
saveDir = fullfile(matRad_cfg.primaryUserFolder, 'dataPaper', 'Figures', 'doseCalculation', 'MCengines', 'slab_SOBP_2');
texName = 'SOBPslabs_allParticles.tex';

halfWidth = 1;        % average over (2*halfWidth+1)^2 voxels (y,z) around the central axis
savePlots = true;     % write the .tex / .txt files
addLegend = true;     % legend in the first panel of the TikZ figure

xLim = [0 200];       % depth axis [mm]
yLim = [];            % dose axis [Gy]; empty -> [0, ceil(1.3*max dose)]

% engines: display name, candidate variable names, line color
% (the first row is the analytical reference, read from the analytical file)
engines = {
           'HongPB',   {'doseSOBP'},                 [0    0    0]
           'TOPAS',    {'doseTopasIon', 'doseTopas'}, [0.80 0.20 0.20]
           'MCsquare', {'doseMCsquare'},             [0.12 0.47 0.71]
           'FRED',     {'doseFred'},                 [0.17 0.63 0.17]
          };

% shaded structures along the beam axis: cst name, fill color (MATLAB rgb), TikZ fill
bands = {
         'SlabLow',  [0.94 0.94 0.94], 'black!6'
         'SlabHigh', [0.82 0.82 0.82], 'black!18'
         'TARGET',   [0.89 0.89 0.89], 'black!11'
        };

%% Load doses and extract the depth-dose profiles
P = struct('depth', cell(1, nPart), 'profiles', [], 'engIdx', [], 'bandLim', []);

for i = 1:nPart
    p = particles{i};

    anaFile = fullfile(anaDir, [p '_SOBPslabs_analytical_2.mat']);
    if ~isfile(anaFile)
        matRad_cfg.dispWarning('%s: analytical file not found (%s)', p, anaFile);
        continue
    end
    S  = load(anaFile, 'ct', 'cst', 'pln', 'doseSOBP');
    ct = S.ct;

    if isfield(ct, 'x')
        xCoord = ct.x;
    else
        xCoord = ct.resolution.x * (1:ct.cubeDim(2));
    end
    P(i).depth = xCoord - xCoord(1);

    isoIdx = matRad_world2cubeIndex(S.pln.propStf.isoCenter, ct); % [yIdx xIdx zIdx]
    yIdx   = isoIdx(1) + (-halfWidth:halfWidth);
    zIdx   = isoIdx(3) + (-halfWidth:halfWidth);
    getProfile = @(d) squeeze(mean(d(yIdx, :, zIdx), [1 3]));

    % collect all available doses (analytical + MC)
    doses = {S.doseSOBP};
    P(i).engIdx = 1;
    mcFile = fullfile(mcDir, [p '_SOBPslabs_MC_2.mat']);
    if isfile(mcFile)
        vars = whos('-file', mcFile);
        vars = {vars.name};
        for e = 2:size(engines, 1)
            v = engines{e, 2}(ismember(engines{e, 2}, vars));
            if isempty(v)
                continue
            end
            M = load(mcFile, v{1});
            if ~isempty(M.(v{1})) && max(M.(v{1})(:)) > 0
                doses{end + 1}       = M.(v{1}); %#ok<SAGROW>
                P(i).engIdx(end + 1) = e;
            end
        end
    end
    P(i).profiles = cellfun(getProfile, doses, 'UniformOutput', false);
    matRad_cfg.dispInfo('%s: %s\n', p, strjoin(engines(P(i).engIdx, 1)', ', '));

    % depth extent of slabs / target on the central axis (voxel edges)
    P(i).bandLim = nan(size(bands, 1), 2);
    for b = 1:size(bands, 1)
        row = find(strcmp(S.cst(:, 2), bands{b, 1}), 1);
        if isempty(row)
            continue
        end
        [ySub, xSub, zSub] = ind2sub(ct.cubeDim, S.cst{row, 4}{1});
        xOnAxis = xSub(ySub == isoIdx(1) & zSub == isoIdx(3));
        if isempty(xOnAxis)
            continue
        end
        P(i).bandLim(b, :) = [P(i).depth(min(xOnAxis)) - ct.resolution.x / 2, ...
                             P(i).depth(max(xOnAxis)) + ct.resolution.x / 2];
    end
end

if isempty(yLim)
    maxDose = max(cellfun(@(c) max(cellfun(@max, c)), {P(~cellfun(@isempty, {P.profiles})).profiles}));
    yLim    = [0 ceil(1.3 * maxDose)];
end

%% MATLAB figure
f = figure('Name', 'SOBP slabs: analytical vs. MC', 'Color', 'w');
if isprop(f, 'Theme')
    f.Theme = 'light';
end % R2025a+ may default to dark mode
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
hLines = cell(1, nPart);

for i = 1:nPart
    ax = nexttile;
    hold(ax, 'on');
    if isempty(P(i).profiles)
        title(ax, [panelLabels{i} ' (no data)']);
        continue
    end

    for b = 1:size(bands, 1)
        if any(isnan(P(i).bandLim(b, :)))
            continue
        end
        patch(ax, P(i).bandLim(b, [1 2 2 1]), yLim([1 1 2 2]), bands{b, 2}, ...
              'EdgeColor', 'none', 'HandleVisibility', 'off');
    end

    hLines{i} = gobjects(1, numel(P(i).profiles));
    for k = 1:numel(P(i).profiles)
        e = P(i).engIdx(k);
        hLines{i}(k) = plot(ax, P(i).depth, P(i).profiles{k}, 'LineWidth', 1.5, ...
                            'Color', engines{e, 3}, 'DisplayName', engines{e, 1});
    end

    xlim(ax, xLim);
    ylim(ax, yLim);
    grid(ax, 'on');
    box(ax, 'on');
    ax.Layer = 'top';
    xlabel(ax, 'Depth [mm]');
    ylabel(ax, 'Dose [Gy]');
    text(ax, 0.97, 0.95, panelLabels{i}, 'Units', 'normalized', 'FontWeight', 'bold', ...
         'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
         'Color', 'k', 'EdgeColor', 'k', 'BackgroundColor', 'w');
    if i == 1
        legend(ax, 'show', 'Location', 'northwest');
    end
end

%% TikZ / pgfplots export
if savePlots
    if ~exist(saveDir, 'dir')
        mkdir(saveDir);
    end

    tex = {};
    tex{end + 1} = '\documentclass[tikz,border=2pt]{standalone}';
    tex{end + 1} = '\usepackage{pgfplots}';
    tex{end + 1} = '\usepgfplotslibrary{groupplots}';
    tex{end + 1} = '\pgfplotsset{compat=1.17}';
    tex{end + 1} = '\def\profileLineWidth{1pt}';
    tex{end + 1} = '\begin{document}';
    tex{end + 1} = '\begin{tikzpicture}';
    tex{end + 1} = '\begin{groupplot}[';
    tex{end + 1} = '    group style={group size=2 by 2, horizontal sep=1.6cm, vertical sep=1.6cm},';
    tex{end + 1} = '    width=6.5cm, height=5cm,';
    tex{end + 1} = sprintf('    xmin=%g, xmax=%g, ymin=%g, ymax=%g,', xLim, yLim);
    tex{end + 1} = '    xlabel={Depth [mm]}, ylabel={Dose [Gy]},';
    tex{end + 1} = '    grid=major, axis on top,';
    tex{end + 1} = '    tick label style={font=\footnotesize}, label style={font=\footnotesize},';
    tex{end + 1} = '    legend style={font=\scriptsize, draw=none, fill=white, fill opacity=0.8, text opacity=1},';
    tex{end + 1} = '    legend cell align=left,';
    tex{end + 1} = ']';

    for i = 1:nPart
        tex{end + 1} = ''; %#ok<SAGROW>
        tex{end + 1} = sprintf('%% ---------------- %s ----------------', particles{i}); %#ok<SAGROW>
        if i == 1 && addLegend
            tex{end + 1} = '\nextgroupplot[legend pos=north west]'; %#ok<SAGROW>
        else
            tex{end + 1} = '\nextgroupplot'; %#ok<SAGROW>
        end
        if isempty(P(i).profiles)
            continue
        end

        % shaded slabs / target (drawn first, i.e. behind the curves)
        for b = 1:size(bands, 1)
            if any(isnan(P(i).bandLim(b, :)))
                continue
            end
            tex{end + 1} = sprintf('\\fill[%s] (axis cs:%.2f,%g) rectangle (axis cs:%.2f,%g); %% %s', ...
                                 bands{b, 3}, P(i).bandLim(b, 1), yLim(1), P(i).bandLim(b, 2), yLim(2), bands{b, 1}); %#ok<SAGROW>
        end

        % curves: written to a per-particle .txt and inlined here
        txtFile = fullfile(saveDir, sprintf('%s_SOBPslabs_profiles.txt', particles{i}));
        opts = struct('append', false, 'forgetPlot', ~(i == 1 && addLegend), 'precision', 4);
        matRad_linesToTikzFile(hLines{i}, txtFile, opts, 'profileLineWidth');
        tex{end + 1} = fileread(txtFile); %#ok<SAGROW>
        if i == 1 && addLegend
            tex{end + 1} = sprintf('\\legend{%s}', strjoin(engines(P(i).engIdx, 1)', ',')); %#ok<SAGROW>
        end

        tex{end + 1} = sprintf(['\\node[draw, fill=white, anchor=north east, font=\\footnotesize\\bfseries] ' ...
                              'at (rel axis cs:0.97,0.96) {%s};'], panelLabels{i}); %#ok<SAGROW>
    end

    tex{end + 1} = '\end{groupplot}';
    tex{end + 1} = '\end{tikzpicture}';
    tex{end + 1} = '\end{document}';

    fid = fopen(fullfile(saveDir, texName), 'w');
    fprintf(fid, '%s\n', tex{:});
    fclose(fid);
    matRad_cfg.dispInfo('TikZ figure written to %s\n', fullfile(saveDir, texName));
end
