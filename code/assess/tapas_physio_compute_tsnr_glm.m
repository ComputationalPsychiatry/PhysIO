function [image, fileImage, ratio, fileRatio] = ...
    tapas_physio_compute_tsnr_glm(SPM, iC, iCForRatio, doInvert, method)
% Compute residual tSNR or mean-signal t-score using an estimated SPM GLM.
% Internal implementation of the two non-legacy assessment methods.
% Use tapas_physio_compute_tsnr_spm for defaults and method documentation.
%
% Reuses SPM's space utilities, filtering, residual covariance and image IO.
% Reduced models reuse the full fit's whitening; they do not re-estimate
% temporal correlations. Data are processed in chunks, without 4-D residual
% files or changes to SPM.mat, beta images or contrasts.
%
% See also tapas_physio_compute_tsnr_spm spm_sp spm_SpUtil spm_filter
%
% This file is part of the PhysIO Toolbox, released under the GNU General
% Public License (GPL), version 3 or later. See COPYING for details.

if ~isstruct(SPM)
    if iscell(SPM), SPM = SPM{1}; end
    loaded = load(SPM, 'SPM');
    SPM = loaded.SPM;
end
method = validatestring(method, {'corbin_spm_style', 'zhai_afni_style'});
validate_index(iC, SPM);
if ~isempty(iCForRatio), validate_index(iCForRatio, SPM); end
validateattributes(doInvert, {'numeric', 'logical'}, {'scalar', 'binary'});

% Resolve relative SPM image paths without changing the caller's directory.
oldDir = pwd;
restoreDir = onCleanup(@() cd(oldDir));
cd(SPM.swd);
SPM.swd = pwd;
nScan = size(SPM.xX.X, 1);
if nScan < 2 || numel(SPM.xY.VY) ~= nScan
    error('tapas:physio:tsnr:Scans', 'SPM must contain at least two matching scans.');
end
if spm_mesh_detect(SPM.xY.VY)
    error('tapas:physio:tsnr:Images', 'The new methods require volumetric SPM data.');
end

% SPM fMRI session constants form a partition of the acquisition rows.
constants = [];
if isfield(SPM.xX, 'iB'), constants = SPM.xX.iB; end
if isempty(constants) || any(any(abs(SPM.xX.X(:,constants) - ...
        round(SPM.xX.X(:,constants))) > 1e-10)) || ...
        any(any(SPM.xX.X(:,constants) < 0)) || ...
        any(abs(sum(SPM.xX.X(:,constants), 2) - 1) > 1e-10)
    error('tapas:physio:tsnr:Constants', ...
        'SPM.xX.iB must identify nonoverlapping unit session constants.');
end
indices = iC;
if ~isempty(iCForRatio), indices(2) = iCForRatio; end
for j = 1:numel(indices)
    states(j) = prepare_model(SPM, indices(j), doInvert, constants, method); %#ok<AGROW>
end
if strcmp(method, 'zhai_afni_style') && rcond(full(SPM.xX.W)) < eps
    error('tapas:physio:tsnr:Whitening', ...
        'Unwhitened residuals require an invertible SPM.xX.W.');
end

dim = SPM.xY.VY(1).dim(1:3);
nVoxel = prod(dim);
maps = NaN(nVoxel, numel(states));
% Allow space for input, transformed data and residuals within SPM's budget.
chunkSize = max(1, floor(spm_get_defaults('stats.maxmem') / (8*nScan*4)));
for first = 1:chunkSize:nVoxel
    chunk = first:min(first+chunkSize-1, nVoxel);
    inMask = spm_data_read(SPM.VM, chunk) > 0;
    voxels = chunk(inMask(:)');
    if isempty(voxels), continue; end
    y = zeros(nScan, numel(voxels));
    for scan = 1:nScan
        y(scan,:) = spm_data_read(SPM.xY.VY(scan), voxels);
    end
    valid = all(isfinite(y), 1);
    y = y(:,valid);
    voxels = voxels(valid);
    if isempty(voxels), continue; end
    signalMean = mean(y, 1);
    yw = spm_filter(SPM.xX.K, SPM.xX.W*y);
    for j = 1:numel(states)
        state = states(j);
        residual = spm_sp('r', state.space, yw);
        if strcmp(method, 'corbin_spm_style')
            beta = state.projector*yw;
            resMS = sum(residual.^2, 1)/state.trRV;
            values = (state.meanContrast'*beta) ./ sqrt(resMS*state.meanVariance);
        else
            % Undo W only: retain removal of SPM's temporal-filter subspace.
            % This is y minus the nuisance, intercept and implicit drift fit
            % in original signal units (the analogue of AFNI -Rerrts).
            residual = SPM.xX.W \ residual;
            values = signalMean ./ std(residual, 0, 1);
        end
        values(~isfinite(values)) = NaN;
        maps(voxels,j) = values;
    end
end

files = cell(size(indices));
for j = 1:numel(indices)
    files{j} = fullfile(SPM.swd, sprintf('tSNR_%s_con%04d.nii', method, indices(j)));
    write_map(SPM.xY.VY(1), files{j}, reshape(maps(:,j), dim), method);
end
image = reshape(maps(:,1), dim);
fileImage = files{1};
ratio = [];
fileRatio = [];
if numel(indices) == 2
    ratio = reshape(maps(:,1)./maps(:,2), dim);
    ratio(~isfinite(ratio) | reshape(maps(:,2) <= 0, dim)) = NaN;
    fileRatio = fullfile(SPM.swd, sprintf( ...
        'tSNRRatio_%s_con%04dvs%04d.nii', method, iC, iCForRatio));
    write_map(SPM.xY.VY(1), fileRatio, ratio, ['Ratio: ' method]);
end
end

function state = prepare_model(SPM, index, doInvert, constants, method)
% Match the legacy contrast-selection interface, with baseline-aware fits.
nColumn = size(SPM.xX.X, 2);
if isnan(index)
    columns = 1:nColumn;
elseif index == 0
    columns = [];
else
    contrast = SPM.xCon(index);
    if ~strcmp(contrast.STAT, 'F')
        error('tapas:physio:tsnr:Contrast', 'Nuisance selection requires an F-contrast.');
    end
    if ~doInvert && isnumeric(contrast.iX0)
        columns = contrast.iX0;
    else
        % Whole-column tests only: general weighted contrasts do not specify
        % a unique nuisance model in the original signal space.
        columns = find(any(contrast.c ~= 0, 2))';
        if rank(full(contrast.c)) ~= numel(columns)
            error('tapas:physio:tsnr:Contrast', ...
                'Use an F-contrast selecting whole columns, not a weighted difference.');
        end
        if ~doInvert, columns = setdiff(1:nColumn, columns); end
    end
end
columns = union(columns, constants);
state.space = spm_sp('Set', spm_filter(SPM.xX.K, SPM.xX.W*SPM.xX.X(:,columns)));
state.projector = spm_sp('x-', state.space);
state.trRV = spm_SpUtil('trRV', state.space, SPM.xX.V);
if state.trRV <= 0
    error('tapas:physio:tsnr:DegreesOfFreedom', 'The selected model has no residual DoF.');
end
state.meanContrast = zeros(numel(columns), 1);
[~, positions] = ismember(constants, columns);
state.meanContrast(positions) = mean(SPM.xX.X(:,constants), 1);
state.meanVariance = NaN;
if strcmp(method, 'corbin_spm_style')
    if ~spm_SpUtil('isCon', state.space, state.meanContrast)
        error('tapas:physio:tsnr:MeanNotEstimable', ...
            'The session-mean contrast is not estimable in this model.');
    end
    % Exactly the Bcov and contrast-variance construction used by spm_spm
    % and spm_contrasts, recomputed for the selected reduced design.
    Bcov = state.projector*SPM.xX.V*state.projector';
    state.meanVariance = state.meanContrast'*Bcov*state.meanContrast;
    if state.meanVariance <= 0
        error('tapas:physio:tsnr:MeanNotEstimable', 'The mean contrast has zero variance.');
    end
end
end

function validate_index(index, SPM)
validateattributes(index, {'numeric'}, {'scalar', 'real'});
if isnan(index), return; end
if ~isfinite(index) || index < 0 || index ~= fix(index) || ...
        (index > 0 && (~isfield(SPM, 'xCon') || index > numel(SPM.xCon)))
    error('tapas:physio:tsnr:ContrastIndex', 'Use 0, NaN or an existing contrast index.');
end
end

function write_map(template, filename, data, description)
volume = struct('fname', filename, 'dim', template.dim(1:3), ...
    'dt', [spm_type('float32') spm_platform('bigend')], ...
    'mat', template.mat, 'pinfo', [1 0 0]', 'descrip', description);
spm_write_vol(volume, data);
end
