clear all;
matRad_cfg = MatRad_Config.instance();
load('LIVER.mat');

outDir = fullfile(matRad_cfg.primaryUserFolder, 'dataPaper', 'VHEE');

outFile = fullfile(outDir, 'VHEE_liver.mat');
load(fullfile(outFile));

% All figure parts and the final PDF go into this folder
saveDir = fullfile(matRad_cfg.primaryUserFolder, 'dataPaper', 'Figures', 'VHEE');
if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end

numFractions = 30;
doseCube = doseVHEE * numFractions;
doseMax = 50; % Gy, upper limit of the dose color scale and the DVH dose axis
isoRefDose = 50; % Gy, reference dose for the isodose lines

% structures shown in the DVH, and their colors (also used for the contours in the slice)
structIdx = [23, 10, 11, 16, 15];
structName = {'Healthy liver', 'Heart', 'Spinal cord', 'PTV', 'Body'};
structColor = {[0.55 0.35 0.75], [0.87 0.54 0.16], [0.35 0.70 0.90], [0 0 0], [0.80 0.20 0.20]};
for i = 1:numel(structIdx)
    cst{structIdx(i), 5}.visibleColor = structColor{i};
end

%% LEFT: dose distribution slice
lowCTLim = -400;
higCtLim = 1140;

level = -580;

sliceIdx = 130;
xLimits = [50, 130];
yLimits = [50, 130];

% contours only for the structures shown in the DVH
voiSelection = zeros(1, size(cst, 1));
voiSelection(structIdx) = 1;

% dose colormap; also set on the figure, since matlab2tikz exports the colorbar from the figure colormap
doseCMap = jet(128);

f = figure;
colormap(f, doseCMap);
movegui(gcf(), 'southwest');
f.Position(3:4) = [900, 900];
[hCMap, hDose, hCt, hContour, hIsoDose] = matRad_plotSlice(ct, 'cst', cst, ...
                                                           'axesHandle', gca(), ...
                                                           'dose', double(doseCube), ...
                                                           'plane', 3, ...
                                                           'slice', sliceIdx, ...
                                                           'doseIsoLevels', isoRefDose * [50, 70, 80, 95, 105] ./ 100, ...
                                                           'ctWindow', [lowCTLim, higCtLim] + level, ...
                                                           'alpha', 0.55, ...
                                                           'doseWindow', [0, doseMax], ...
                                                           'doseColorMap', doseCMap, ...
                                                           'voiSelection', voiSelection);

xlim(xLimits);
ylim(yLimits);

hCMap.Label.String = 'Dose [Gy]';
hCMap.Label.Color = 'k';

title('');
xlabel('');
ylabel('');

% writes DoseDist.tex plus the images DoseDist-1.png / DoseDist-2.png
matlab2tikz('figurehandle', f, 'width', '\textwidth', 'floatFormat', '%.3g', ...
            'fileName', fullfile(saveDir, 'DoseDist.tex'), 'showInfo', false);

%% RIGHT: DVH
dvh = matRad_calcDVH(cst, doseCube, [], linspace(0, doseMax, 300));

dvhFiles = cell(1, numel(structIdx));
for i = 1:numel(structIdx)
    dvhFiles{i} = sprintf('dvh_%s.txt', strrep(structName{i}, ' ', ''));
    % legend entry with the structure name, color matching the contour in the dose slice
    matRad_writeTickzDVH(dvh(structIdx(i)), fullfile(saveDir, dvhFiles{i}), ...
                         structName{i}, cst{structIdx(i), 5}.visibleColor);
end

%% Combine both into one figure and compile it to PDF
figName = 'VHEE_figure';
% total figure width = \linewidth of the target document, so it can be included unscaled
% (345pt = standard article class; check \the\linewidth in your paper and adjust)
lineWidth = '345pt';

tex = {
       '\documentclass[border=0pt]{standalone}'
       '\usepackage{pgfplots}'
       '\pgfplotsset{compat=1.18, every axis/.append style={font=\footnotesize}, every colorbar/.append style={width=0.2cm}}'
       '\tikzset{every picture/.append style={baseline=(current axis.south)}} % align both panels at the axis bottom'
       ['\newlength{\figwidth}\setlength{\figwidth}{' lineWidth '}']
       '\newlength{\panelsize}'
       '\newsavebox{\figbox}'
       '\newcommand{\vheefigure}{%'
       '\setlength{\textwidth}{\panelsize}% DoseDist.tex sizes the dose slice with \textwidth'
       '\input{DoseDist.tex}%'
       '\hspace{0.2cm}%'
       '\begin{tikzpicture}'
       '\begin{axis}['
       '    scale only axis, width=\panelsize, height=\panelsize,'
       '    xlabel={Dose [Gy]}, ylabel={Volume [\%]},'
       sprintf('    xmin=0, xmax=%g, ymin=0, ymax=105, ytick={0,20,...,100},', doseMax)
       '    grid=major,'
       '    every axis plot post/.append style={line width=1pt}, % thinner DVH lines (overrides the 2pt in the dvh files)'
       '    legend style={at={(0.5,1.02)}, anchor=south, legend columns=3, font=\footnotesize, draw=none,'
       '                  /tikz/every even column/.append style={column sep=0.3cm}},'
       '    legend cell align=left,'
       ']'
      };
tex = [tex; cellfun(@(s) ['\input{' s '}'], dvhFiles(:), 'UniformOutput', false)];
tex = [tex; {
             '\end{axis}'
             '\end{tikzpicture}%'
             '}'
             '\begin{document}'
             '% trial run with 5cm panels to measure the space taken by labels, colorbar and gap,'
             '% then size both panels so the whole figure is exactly \figwidth wide'
             '\setlength{\panelsize}{5cm}%'
             '\sbox{\figbox}{\vheefigure}%'
             '\setlength{\panelsize}{\dimexpr(\figwidth-\wd\figbox+10cm)/2\relax}%'
             '\vheefigure'
             '\end{document}'
            }];

texFile = fullfile(saveDir, [figName '.tex']);
fid = fopen(texFile, 'w');
fprintf(fid, '%s\n', tex{:});
fclose(fid);

% compile with lualatex (handles the large tables better than pdflatex)
oldDir = cd(saveDir);
restoreDir = onCleanup(@() cd(oldDir));
[status, cmdOut] = system(['lualatex -interaction=nonstopmode -halt-on-error ' figName '.tex']);
clear restoreDir;

if status ~= 0
    matRad_cfg.dispWarning('lualatex failed, see %s.log:\n%s', fullfile(saveDir, figName), cmdOut);
else
    delete(fullfile(saveDir, [figName '.aux']), fullfile(saveDir, [figName '.log']));
    matRad_cfg.dispInfo('Figure written to %s\n', fullfile(saveDir, [figName '.pdf']));
end
