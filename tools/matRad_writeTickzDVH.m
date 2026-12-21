function matRad_writeTickzDVH(dvh, filename, legendName, color)
% matRad_writeTickzDVH writes a single DVH curve as a PGFPlots \addplot
% snippet that can be \input into a pgfplots axis environment.
%
% call
%   matRad_writeTickzDVH(dvh, filename)
%   matRad_writeTickzDVH(dvh, filename, legendName)
%   matRad_writeTickzDVH(dvh, filename, legendName, color)
%
% input
%   dvh:        one DVH struct (from matRad_calcDVH) with fields
%               doseGrid and volumePoints
%   filename:   output file
%   legendName: (optional) legend entry text. If empty/omitted, the plot is
%               written with 'forget plot' and gets no legend entry.
%   color:      (optional) pgf color name (char, e.g. 'red') or RGB triplet
%               in [0,1] (e.g. cst{i,5}.visibleColor). Default: 'mycolor1'

if nargin < 3
    legendName = '';
end
if nargin < 4 || isempty(color)
    color = 'mycolor1';
end

if isnumeric(color)
    colorStr = sprintf('{rgb,1:red,%.4f;green,%.4f;blue,%.4f}', color(1), color(2), color(3));
else
    colorStr = color;
end

fid = fopen(filename, 'w');
if fid == -1
    error('Could not open file "%s" for writing.', filename);
end

% Write PGFPlots header; 'forget plot' excludes the curve from the legend
if isempty(legendName)
    fprintf(fid, '\\addplot [color=%s, line width=2.0pt, forget plot]', colorStr);
else
    fprintf(fid, '\\addplot [color=%s, line width=2.0pt]', colorStr);
end
fprintf(fid, '  table[row sep=crcr]{%%\n');

% Write data rows
for i = 1:length(dvh.doseGrid)
    fprintf(fid, '%.6f\t%.6f\\\\ ', dvh.doseGrid(i), dvh.volumePoints(i));
end

% Close the table
fprintf(fid, '};\n');

% Legend entry
if ~isempty(legendName)
    fprintf(fid, '\\addlegendentry{%s}\n', legendName);
end

fclose(fid);

fprintf('Data successfully written to "%s".\n', filename);

end
