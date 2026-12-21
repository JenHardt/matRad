%% Script: HDR brachytherapy plan on the PROSTATE phantom
clear;
matRad_rc;
matRad_cfg = MatRad_Config.instance();

load('PROSTATE.mat', 'ct', 'cst');

disp(cst{6, 6}{1});

% Following frequently prescribed planning doses of 15 Gy
% (https://pubmed.ncbi.nlm.nih.gov/22559663/) objectives can be updated to:

% the planning target was changed to the clinical segmentation of the
% prostate bed.
cst{5, 3}    = 'TARGET';
cst{5, 6}{1} = struct(DoseObjectives.matRad_SquaredUnderdosing(100, 15));
cst{5, 6}{2} = struct(DoseObjectives.matRad_SquaredOverdosing(100, 17.5));
cst{6, 5}.Priority = 1;

% In this example, the lymph nodes will not be part of the treatment:
cst{7, 6}    =  [];
cst{7, 3}    =  'OAR';

% A PTV is not needed, but we will use it to control the dose fall off
cst{6, 3}    =  'OAR';
cst{6, 6}{1} =  struct(DoseObjectives.matRad_SquaredOverdosing(100, 12));
cst{6, 5}.Priority = 2;

% Rectum Objective
cst{1, 6}{1} = struct(DoseObjectives.matRad_SquaredOverdosing(10, 7.5));

% Bladder Objective
cst{8, 6}{1} = struct(DoseObjectives.matRad_SquaredOverdosing(10, 7.5));

% Body NT objective
cst{9, 6}{1} = struct(DoseObjectives.matRad_SquaredOverdosing(100, 5));

pln.radiationMode  = 'brachy';
pln.machine        = 'HDR';
pln.bioModel       = 'none';
pln.multScen       = 'nomScen';
pln.numOfFractions = 1;

pln.propStf.needle.seedDistance = 10;
pln.propStf.needle.seedsNo      = 7;
pln.propStf.bixelWidth          = 3;
pln.propStf.template.type       = 'checkerboard';
% pln.propStf.template.root       = matRad_getTemplateRoot(ct,cst);

pln.propDoseCalc.engine            = 'TG43';
pln.propDoseCalc.TG43approximation = '2D';
pln.propDoseCalc.doseGrid.resolution.x = 3;
pln.propDoseCalc.doseGrid.resolution.y = 3;
pln.propDoseCalc.doseGrid.resolution.z = 3;

pln.propOpt.optimizer = 'IPOPT';

stf       = matRad_generateStf(ct, cst, pln);
%%

dij       = matRad_calcDoseInfluence(ct, cst, stf, pln);

%%
matRad_cfg.defaults.propOpt.maxIter = 1500;
resultGUI = matRad_fluenceOptimization(dij, cst, pln);
l;
doseBrachy = resultGUI.physicalDose;
w          = resultGUI.w;
%%
matRad_cfg = MatRad_Config.instance();
outDir = fullfile(matRad_cfg.primaryUserFolder, 'dataPaper', 'brachytherapy');
if ~isfolder(outDir)
    mkdir(outDir);
end
save(fullfile(outDir, 'brachy_prostate.mat'), 'ct', 'cst', 'pln', 'stf', 'w', 'doseBrachy');
% load(fullfile(outDir, 'brachy_prostate.mat'));
isoIdx = matRad_world2cubeIndex(matRad_getIsoCenter(cst, ct), ct);
figure('Color', 'w');
matRad_plotSlice(ct, 'axesHandle', gca, 'cst', cst, 'dose', doseBrachy, 'plane', 3, 'slice', isoIdx(3), 'doseWindow', [0, 14]);
