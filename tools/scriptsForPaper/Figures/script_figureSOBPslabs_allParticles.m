%% Script: 2x2 comparison of the slab SOBPs (analytical vs. MC engines)
% For protons, helium, carbon and oxygen this plots
%   Figure 0: dose slice at iso with the averaging bands drawn in
%   Figure 1: depth dose along the central beam axis (x), with the
%             difference of each MC engine to HongPB plotted beneath it
%   Figure 2: lateral profile through the isocenter (y, perpendicular to the beam)
% The analytical (HongPB) dose is always shown; each MC engine (TOPAS,
% MCsquare, FRED) is added when its dose exists and is non-zero.
%
% Inputs (produced by the doseCalculation scripts):
%   analyticalEngines/<particle>_SOBPslabs_analytical_2.mat   -> doseSOBP
%   MCengines/protons_SOBPslabs_MC_2.mat                       -> doseTopas, doseMCsquare, doseFred
%   MCengines/<ion>_SOBPslabs_MC_2.mat                         -> doseTopasIon

clear;
matRad_rc;
matRad_cfg = MatRad_Config.instance();

particles = {'protons', 'helium', 'carbon', 'oxygen'};
nPart     = numel(particles);

anaDir = fullfile(matRad_cfg.primaryUserFolder, 'dataPaper', 'doseCalculation', 'analyticalEngines');
mcDir  = fullfile(matRad_cfg.primaryUserFolder, 'dataPaper', 'doseCalculation', 'MCengines');

halfWidth = 1; % average over (2*halfWidth+1)^2 voxels around the profile line

% MC engines: display name, candidate variable names in the MC .mat file, line color
mcEngines = {
             'TOPAS',    {'doseTopasIon', 'doseTopas'}, [0.85 0.33 0.10]
             'MCsquare', {'doseMCsquare'},             [0.47 0.67 0.19]
             'FRED',     {'doseFred'},                 [0.49 0.18 0.56]
            };
colAna = [0 0.45 0.74];

%% Load analytical and (if available) MC doses
data = struct('ct', cell(1, nPart), 'isoIdx', [], 'doseAna', [], 'mcDoses', [], 'mcIdx', []);

for i = 1:nPart
    p = particles{i};

    anaFile = fullfile(anaDir, [p '_SOBPslabs_analytical_2.mat']);
    if ~isfile(anaFile)
        matRad_cfg.dispWarning('%s: analytical file not found (%s)', p, anaFile);
        continue
    end
    S = load(anaFile, 'ct', 'pln', 'doseSOBP');
    data(i).ct      = S.ct;
    data(i).doseAna = S.doseSOBP;
    data(i).isoIdx  = matRad_world2cubeIndex(S.pln.propStf.isoCenter, S.ct); % [yIdx xIdx zIdx]

    % MC doses: keep every engine whose variable exists and holds a non-zero dose
    data(i).mcDoses = {};
    data(i).mcIdx   = [];
    mcFile = fullfile(mcDir, [p '_SOBPslabs_MC_2.mat']);
    if isfile(mcFile)
        vars = whos('-file', mcFile);
        vars = {vars.name};
        for e = 1:size(mcEngines, 1)
            v = mcEngines{e, 2}(ismember(mcEngines{e, 2}, vars));
            if isempty(v)
                continue
            end
            M = load(mcFile, v{1});
            dose = M.(v{1});
            if ~isempty(dose) && max(dose(:)) > 0
                data(i).mcDoses{end + 1} = dose;
                data(i).mcIdx(end + 1)   = e;
            end
        end
    end

    if isempty(data(i).mcIdx)
        matRad_cfg.dispInfo('%s: no MC dose available, plotting analytical only.\n', p);
    else
        matRad_cfg.dispInfo('%s: MC engines found: %s\n', p, strjoin(mcEngines(data(i).mcIdx, 1)', ', '));
    end
end

%% Coordinates and averaging windows (shared by all figures)
for i = 1:nPart
    if isempty(data(i).doseAna)
        continue
    end
    ct = data(i).ct;
    if isfield(ct, 'x') && isfield(ct, 'y')
        data(i).xCoord = ct.x;
        data(i).yCoord = ct.y;
    else
        data(i).xCoord = ct.resolution.x * (1:ct.cubeDim(2));
        data(i).yCoord = ct.resolution.y * (1:ct.cubeDim(1));
    end
    data(i).depth   = data(i).xCoord - data(i).xCoord(1);                 % depth from phantom edge
    data(i).lateral = data(i).yCoord - data(i).yCoord(data(i).isoIdx(1)); % 0 at the isocenter
    data(i).yAvg = data(i).isoIdx(1) + (-halfWidth:halfWidth); % lateral rows averaged for the depth dose
    data(i).xAvg = data(i).isoIdx(2) + (-halfWidth:halfWidth); % depth columns averaged for the lateral profile
    data(i).zAvg = data(i).isoIdx(3) + (-halfWidth:halfWidth); % slices averaged for both profiles
end

% helper: text describing an averaging window
avgText = @(ax, idx, res) sprintf('%s: %.1f mm wide (%d vox)', ax, numel(idx) * res, numel(idx));

%% Figure 0: where the averaging is done (analytical dose, slice z = iso)
figure('Name', 'SOBP slabs: averaging regions', 'Color', 'w');
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for i = 1:nPart
    nexttile;
    hold on;
    if isempty(data(i).doseAna)
        title([particles{i} ' (no data)']);
        continue
    end
    d   = data(i);
    res = d.ct.resolution;

    imagesc(d.depth, d.lateral, d.doseAna(:, :, d.isoIdx(3)));
    axis image;
    set(gca, 'YDir', 'normal');
    colormap(gca, 'jet');
    cb = colorbar;
    cb.Label.String = 'physical dose [Gy]';

    % band averaged for the depth dose (all depths, yAvg rows)
    yLo = d.lateral(d.yAvg(1))   - res.y / 2;
    yHi = d.lateral(d.yAvg(end)) + res.y / 2;
    hD = rectangle('Position', [d.depth(1) - res.x / 2, yLo, d.depth(end) - d.depth(1) + res.x, yHi - yLo], ...
                   'EdgeColor', 'w', 'LineWidth', 1.5);

    % band averaged for the lateral profile (all lateral positions, xAvg columns)
    xLo = d.depth(d.xAvg(1))   - res.x / 2;
    xHi = d.depth(d.xAvg(end)) + res.x / 2;
    hL = rectangle('Position', [xLo, d.lateral(1) - res.y / 2, xHi - xLo, d.lateral(end) - d.lateral(1) + res.y], ...
                   'EdgeColor', 'm', 'LineWidth', 1.5, 'LineStyle', '--');

    % dummy lines for the legend (rectangles do not show up in legends)
    plot(nan, nan, 'w-', 'LineWidth', 1.5, 'DisplayName', 'depth-dose band');
    plot(nan, nan, 'm--', 'LineWidth', 1.5, 'DisplayName', 'lateral-profile band');
    legend('show', 'Location', 'southoutside', 'Orientation', 'horizontal', 'TextColor', 'k');

    xlabel('depth [mm]');
    ylabel('lateral position y [mm]');
    title(particles{i});
    subtitle(sprintf('slice z = iso; both bands also averaged over %s', avgText('z', d.zAvg, res.z)));
end

%% Figure 1: depth dose along the central beam axis, with difference to HongPB below
% Each particle gets a block of tile rows: nRowsDose rows for the depth dose and
% nRowsDiff rows for the difference (engine - HongPB) in % of the HongPB maximum.
nRowsDose  = 3;
nRowsDiff  = 2;
nRowsBlock = nRowsDose + nRowsDiff;
figure('Name', 'SOBP slabs depth dose: analytical vs. MC', 'Color', 'w');
nBlockRows = ceil(nPart / 2);
tiledlayout(nRowsBlock * nBlockRows, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for i = 1:nPart
    col      = mod(i - 1, 2) + 1;
    blockRow = floor((i - 1) / 2);
    tileDose = (nRowsBlock * blockRow)             * 2 + col;
    tileDiff = (nRowsBlock * blockRow + nRowsDose) * 2 + col;

    axDose = nexttile(tileDose, [nRowsDose 1]);
    hold(axDose, 'on');
    if isempty(data(i).doseAna)
        title(axDose, [particles{i} ' (no data)']);
        continue
    end
    d   = data(i);
    res = d.ct.resolution;
    getProfile = @(dose) squeeze(mean(dose(d.yAvg, :, d.zAvg), [1 3]));

    profAna = getProfile(d.doseAna);
    normAna = max(profAna);

    plot(axDose, d.depth, profAna, 'LineWidth', 2, 'Color', colAna, 'DisplayName', 'HongPB');
    for e = 1:numel(d.mcIdx)
        plot(axDose, d.depth, getProfile(d.mcDoses{e}), 'LineWidth', 2, ...
             'Color', mcEngines{d.mcIdx(e), 3}, 'DisplayName', mcEngines{d.mcIdx(e), 1});
    end

    % mark the depth window used for the lateral profile
    % xregion(axDose,d.depth(d.xAvg(1))-res.x/2, d.depth(d.xAvg(end))+res.x/2, ...
    %    'FaceColor','m','FaceAlpha',0.15,'DisplayName','lateral-profile band');

    grid(axDose, 'on');
    box(axDose, 'on');
    ylabel(axDose, 'physical dose [Gy]');
    xticklabels(axDose, {});
    title(axDose, particles{i});
    subtitle(axDose, sprintf('averaged over %s, %s around iso', ...
                            avgText('y', d.yAvg, res.y), avgText('z', d.zAvg, res.z)));
    legend(axDose, 'show', 'Location', 'northwest');

    % difference to HongPB (reference)
    axDiff = nexttile(tileDiff, [nRowsDiff 1]);
    hold(axDiff, 'on');
    yline(axDiff, 0, 'Color', colAna, 'LineWidth', 1.5);
    for e = 1:numel(d.mcIdx)
        diffRel = 100 * (getProfile(d.mcDoses{e}) - profAna) / normAna;
        plot(axDiff, d.depth, diffRel, 'LineWidth', 1.5, 'Color', mcEngines{d.mcIdx(e), 3});
    end
    grid(axDiff, 'on');
    box(axDiff, 'on');
    xlabel(axDiff, 'depth [mm]');
    ylabel(axDiff, {'\Delta to HongPB', '[% of max]'});
    linkaxes([axDose axDiff], 'x');
    xlim(axDose, [d.depth(1) d.depth(end)]);
end

%% Figure 2: lateral profile (y) through the isocenter
figure('Name', 'SOBP slabs lateral profile: analytical vs. MC', 'Color', 'w');
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for i = 1:nPart
    nexttile;
    hold on;
    if isempty(data(i).doseAna)
        title([particles{i} ' (no data)']);
        continue
    end
    d   = data(i);
    res = d.ct.resolution;
    getProfile = @(dose) squeeze(mean(dose(:, d.xAvg, d.zAvg), [2 3]));

    plot(d.lateral, getProfile(d.doseAna), 'LineWidth', 2, 'Color', colAna, 'DisplayName', 'HongPB');
    for e = 1:numel(d.mcIdx)
        plot(d.lateral, getProfile(d.mcDoses{e}), 'LineWidth', 2, ...
             'Color', mcEngines{d.mcIdx(e), 3}, 'DisplayName', mcEngines{d.mcIdx(e), 1});
    end

    % mark the lateral window used for the depth dose
    xregion(d.lateral(d.yAvg(1)) - res.y / 2, d.lateral(d.yAvg(end)) + res.y / 2, ...
            'FaceColor', [0.5 0.5 0.5], 'FaceAlpha', 0.2, 'DisplayName', 'depth-dose band');

    grid on;
    box on;
    xlabel('lateral position y [mm]');
    ylabel('physical dose [Gy]');
    title(particles{i});
    subtitle(sprintf('at depth %.1f mm; averaged over %s, %s', ...
                     d.depth(d.isoIdx(2)), avgText('x', d.xAvg, res.x), avgText('z', d.zAvg, res.z)));
    legend('show', 'Location', 'south');
end
