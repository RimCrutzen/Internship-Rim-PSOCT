clearvars
close all
clc

%% ---------------- FILE SETTINGS ----------------

baseFolder = 'F:\PSOCT Rim\01Apr26_SR_RimDeg2_G1Plus_023\Measurement_RimDeg2_G1Plus_023';
subfolders = {'PSOCT'};
contrast = 5;    % [1 = Intensity, 2 = dN, 3 = DOP, 4 = OpAx, 5 = Att]
GPU = 0;

%% ---------------- RADIAL SETTINGS ----------------
nBins = 5;       % number of bins

depthRanges_norm = [
    0.00 0.15   % layer 1
    0.00 0.25   % layer 2
    0.00 0.35   % layer 3
    0.00 0.50   % layer 4
    0.25 0.50   % layer 5
    0.50 0.75   % layer 6
    0.25 0.75   % layer 7
    0.25 1.00   % layer 8
    0.50 1.00   % layer 9
    0.75 1.00   % layer 10
    0.00 1.00   % layer 11
];

layerNames = { ...
    '0–15%', ...
    '0–25%', ...
    '0–35%', ...
    '0–50%', ...
    '25-50%', ...
    '50-75%', ...
    '25–75%', ...
    '25–100%', ...
    '50–100%', ...
    '75–100%', ...
    '0–100%'};
    
nDepths = size(depthRanges_norm,1);

%% ---------------- FIND FILES ----------------

tdmsFiles = {};

for i = 1:length(subfolders)
    folderPath = fullfile(baseFolder, subfolders{i});
    files = dir(fullfile(folderPath, '**', '*.tdms'));
    for j = 1:length(files)
        tdmsFiles{end+1} = fullfile(files(j).folder, files(j).name);
    end
end

nFiles = length(tdmsFiles);

%% ------------ INITIALIZING ALL DATA STORING MATRICES ---------

meanpsvol = cell(nFiles, nDepths);
stdpsvol  = cell(nFiles, nDepths);
countpsvol = cell(nFiles, nDepths);   
medianpsvol = cell(nFiles, nDepths);

depthMean = cell(nFiles, nDepths);
depthMedian = cell(nFiles, nDepths);
depthSTD = cell(nFiles, nDepths);

timestore = zeros(nFiles,1);
autoDepthMasks_all = cell(nFiles,1);

%% ---------------- MAIN LOOP ----------------

for i = 1:nFiles
    
    tdmsFilePath = tdmsFiles{i};
    [filepath, fileName, ~] = fileparts(tdmsFilePath);

    % Extract time from filename (HHMMSS_)
    datePattern = '(\d{6})_';
    tokens = regexp(fileName, datePattern, 'tokens');
    if ~isempty(tokens)
        timestore(i) = str2double(tokens{1}{1});
    else
        timestore(i) = nan;
    end

    % Locate pstif
    files = dir(fullfile([filepath,filesep,'result'], '*.pstif'));
    pstifPath = fullfile(files(1).folder, files(1).name);

    fprintf('Processing file %d / %d\n', i, nFiles);
    
    
    %% -------- LOAD INTENSITY VOLUME --------

    % Load the intensity channel used for tissue segmentation
    psvolInt = single(readPSTIF(pstifPath,1,GPU));

    % Create the cylindrical indenter mask only once.
    % This defines the loaded contact region used throughout the analysis.
    if i == 1
        cylinderMask = create3DCylindricalMask(psvolInt, 408, 256);
    end

    % Generate an intensity-based tissue mask.
    % Median filtering reduces speckle noise before thresholding.
    Mask3D = nan(size(psvolInt),'like',psvolInt);
    Mask3D(customMedfilt3D(psvolInt,[7 7 7]) > 90) = 1;


    %% Filtering of artifacts
    
    % Manually remove image artifacts when present.
    % Coordinates are dataset-specific and can be enabled as required.
    % (:, rows, frames)
    
    %Mask3D(:,270:296,95:116) = nan; %G1_022

    %Mask3D(:,303:371,236:287) = nan; %G1_024

    %Mask3D(:,201:236,241:272) = nan; %G1_023
    %Mask3D(:,285:310,216:247) = nan;
    psvolInt = [];

    %% -------- AUTOMATIC DEPTH SELECTION --------

    % Combine the tissue mask and indenter mask.
    % Only voxels inside cartilage and under the indenter are retained.
    binaryMask = ~isnan(Mask3D) & cylinderMask;
    [Nx, Ny, Nz] = size(binaryMask);
    
    % Determine the cartilage surface by finding the first valid voxel
    surfaceIdx = nan(Ny, Nz);
    
    for z = 1:Nz
        for y = 1:Ny
            x = find(binaryMask(:, y, z), 1, 'first');
            if ~isempty(x)
                surfaceIdx(y, z) = x;
            end
        end
    end
   
    
    % Determine the cartilage bottom by finding the last valid voxel
    bottomIdx = nan(Ny, Nz);
    
    for z = 1:Nz
        for y = 1:Ny
            x = find(binaryMask(:, y, z), 1, 'last');
            if ~isempty(x)
                bottomIdx(y, z) = x;
            end
        end
    end
    
    % Calculate local cartilage thickness for every A-line.
    thickness = bottomIdx - surfaceIdx + 1;



    %% -------- MULTIPLE AUTOMATIC DEPTH SELECTION --------
   
    
    % Create multiple normalized depth masks.
    % Each depth layer is defined as a fraction of the local cartilage thickness.
    autoDepthMasks = false(Nx, Ny, Nz, nDepths);

    for d = 1:nDepths
        for z = 1:Nz
            for y = 1:Ny
    
                s = surfaceIdx(y, z);
                t = thickness(y, z);
    
                if ~isnan(s) && ~isnan(t) && t > 0
    
                    zStart = depthRanges_norm(d,1);
                    zEnd   = depthRanges_norm(d,2);
                        
                    % Convert normalized depth coordinates into voxel coordinates.
                    xStart = max(1, floor(s + zStart * t));
                    xEnd   = min(Nx, ceil(s + zEnd * t));
    
                    if xStart <= xEnd
                        autoDepthMasks(xStart:xEnd, y, z, d) = true;
                    end
    
                end
            end
        end
    end
    


    if i == 1
        disp(['Mean thickness: ', num2str(mean(thickness(~isnan(thickness))))])
        disp(['Min thickness: ', num2str(min(thickness(~isnan(thickness))))])
        disp(['Max thickness: ', num2str(max(thickness(~isnan(thickness))))])
    end

    disp('Automatic selection of multiple depths found')



    %% -------- LOAD OAX VOLUME --------

    % Load the optic axis channel and compute the optic axis uniformity (OAU).
    psvolOAX = single(readPSTIF(pstifPath,4,GPU));
    OAU = computeOAU3D_V2(psvolOAX,[3 3 3],1);

    % Retain only regions with high optic axis uniformity.
    MaskOAX = nan(size(OAU),'like',psvolOAX);
    MaskOAX(customMedfilt3D(OAU,[7 7 7]) > 0.9) = 1;
    psvolOAX = [];

    %% -------- LOAD ATTENUATION --------
    
    % Load the attenuation volume and reduce speckle noise using 3D median filtering.
    psvol = single(readPSTIF(pstifPath,contrast,GPU));
    psvol = customMedfilt3D(psvol,[11 11 11]);

    % Identify regions with very high attenuation values.
    psvolMask = nan(size(psvol),'like',psvol);
    psvolMask(psvol > 80) = 1; 

    invMask = ones(size(MaskOAX));
    invMask(~isnan(MaskOAX)) = NaN;

    % Combine attenuation- and OAU-based masks.
    CompoundMask = ones(size(psvolMask));
    CompoundMask(isnan(psvolMask) | isnan(invMask)) = NaN;

    % Create the final exclusion mask used during attenuation analysis.
    invCompoundMask = ones(size(CompoundMask));
    invCompoundMask(~isnan(CompoundMask)) = NaN;

    disp('Attenuation loading is complete')

    %% -------- RADIAL BIN AVERAGING FOR MULTIPLE DEPTHS --------

    % Calculate attenuation statistics as a function of radial position
    % and normalized cartilage depth.
    [Nx, Ny, Nz] = size(psvol);
    
    % Find the x-slice with the largest cylinder cross-section
    sliceSizes = squeeze(sum(sum(cylinderMask,2),3));
    [~, xMaxSlice] = max(sliceSizes);
    
    cylSlice = squeeze(cylinderMask(xMaxSlice,:,:));
    
    [yInd, zInd] = find(cylSlice);
    
    if isempty(yInd)
        error('Cylinder mask slice is empty! Check create3DCylindricalMask.');
    end
    
    yCenter = mean(yInd);
    zCenter = mean(zInd);
    
    % Calculate the radial distance of every pixel from the indenter center.
    Rmask = sqrt((yInd - yCenter).^2 + (zInd - zCenter).^2);
    rMax = max(Rmask);
    
    edges = linspace(0, rMax, nBins+1);
    
    [yGrid, zGrid] = meshgrid(1:Ny, 1:Nz);
    yGrid = yGrid';
    zGrid = zGrid';
    
    R = sqrt((yGrid - yCenter).^2 + (zGrid - zCenter).^2);
    
    for d = 1:nDepths
        
        % Apply all inclusion criteria:
        % 1) selected depth layer
        % 2) inside the indenter contact region
        % 3) passes attenuation and OAU quality filtering
        % 4) belongs to segmented cartilage tissue

        toLogical = @(x) ~isnan(x) & x ~= 0;
        combinedMask = ...
            toLogical(autoDepthMasks(:,:,:,d)) & ...
            toLogical(cylinderMask) & ...
            toLogical(invCompoundMask) & ...
            toLogical(Mask3D);
        psvolDepth = psvol .* combinedMask;


        % Calculate attenuation statistics over the full selected depth layer.
        vals_depth = psvolDepth;
        vals_depth = vals_depth(~isnan(vals_depth) & vals_depth ~= 0);

        depthMean{i,d} = mean(vals_depth);
        depthMedian{i,d} = median(vals_depth);
        depthSTD{i,d}  = std(vals_depth);
   
        % Initializing mean and median for each ring
        radialMean = nan(nBins,1);
        radialMedian = nan(nBins,1);   
        radialCount = zeros(nBins,1);
        radialSTD  = zeros(nBins,1);
        
        % Divide the contact region into concentric radial bins and
        % calculate attenuation statistics for each bin separately.
    
        for b = 1:nBins
    
            r1 = edges(b);
            r2 = edges(b+1);
    
            mask = (R >= r1) & (R < r2);
    
            logicalMask = repmat(permute(mask,[3 1 2]), [Nx 1 1]);
            subVol = psvolDepth(logicalMask);

            vals = subVol(:);
            vals = vals(~isnan(vals) & vals ~= 0);
            radialMean(b) = mean(vals);
            radialMedian(b) = median(vals);
            radialCount(b) = sum(~isnan(subVol(:)));   
            radialSTD(b) = std(vals);

        end
    
        meanpsvol{i,d} = radialMean;
        medianpsvol{i,d} = radialMedian;  
        countpsvol{i,d} = radialCount;  
        stdpsvol{i,d} = radialSTD;
    
    end
    
    % Store depth masks for later visualization or verification.
    autoDepthMasks_all{i} = autoDepthMasks;
    
    if i == 1
        Ny_store = Ny;
    end

    psvol = [];
    toc;
end

%% ---------------- SORT BY TIME ----------------
% Sort all measurements according to acquisition time.
[sortedTimes, sortIdx] = sort(timestore);

meanpsvol = meanpsvol(sortIdx, :);
medianpsvol = medianpsvol(sortIdx, :);
stdpsvol  = stdpsvol(sortIdx, :);
countpsvol = countpsvol(sortIdx, :);

depthMean = depthMean(sortIdx, :);
depthMedian = depthMedian(sortIdx, :);
depthSTD =  depthSTD(sortIdx, :);


%% ---------------- GET TRUE SCAN TIME ----------------
% Extract the true scan timing from the TDMS acquisition log.
data = tdmsread(tdmsFiles{sortIdx(end)}, ...
                ChannelGroupName = "Acqusition log");

data = data{1};
scanTimeSec = single(data{:,2}*3600 + data{:,3}*60 + data{:,4});

lastValid = find(scanTimeSec ~= 0,1,'last');
if ~isempty(lastValid)
    scanTimeSec = scanTimeSec(1:lastValid);
end

if isempty(scanTimeSec) || scanTimeSec(1) ~= 0
    scanTimeSec = [0; scanTimeSec(:)];
end


% Convert acquisition time from seconds to minutes for plotting.
timeMincount = scanTimeSec/60;
nTime = length(timeMincount);       
nTimes  = size(meanpsvol,1);


%% ---------------- CONVERT TO PHYSICAL UNITS ---------------- 
% Convert attenuation values from 8-bit grayscale units
% to physical attenuation units (mm^-1).
% For birefringence use a scaling factor of 2.2
% For attenuation use a scaling factor of 3.

depthMean = cellfun(@(x) x, depthMean);
depthMean = 3*(depthMean/255);

depthMedian = cellfun(@(x) x, depthMedian);
depthMedian = 3*(depthMedian/255);  

depthSTD = cellfun(@(x) x, depthSTD);
depthSTD = 3*(depthSTD/255);


meanpsvol = cellfun(@(x) 3*(x/255), meanpsvol, 'UniformOutput', false);
medianpsvol = cellfun(@(x) 3*(x/255), medianpsvol, 'UniformOutput', false);
stdpsvol = cellfun(@(x) 3*(x/255), stdpsvol, 'UniformOutput', false);



%% ---------------- PLOT: RADIAL BINS VS TIME/RINGS ----------------

d = 2;   % choose layer

means_mat  = nan(nTimes, nBins);
std_mat    = nan(nTimes, nBins);
median_mat = nan(nTimes, nBins);

for t = 1:nTimes
    means_mat(t,:)  = meanpsvol{t,d};
    std_mat(t,:)    = stdpsvol{t,d};
    median_mat(t,:) = medianpsvol{t,d};
end

meansplot_layer = means_mat';
stdplot_layer   = std_mat';
medianplot_layer = median_mat';

%---------------------

figure(1); clf;

ringNumbers = 1:nBins;
cmap = ametrine(256);
nTimes = length(timeMincount);
cmapIdx = round(linspace(1, size(cmap,1), nTimes));
timeColors = cmap(cmapIdx,:);
timeLegendIdx = round(linspace(1, nTimes, min(nTimes, 10))); % limit clutter
ringLegendIdx = 1:nBins;
ringColors = cmap(round(linspace(1,256,nBins)),:);

% -- MEAN vs RING --
subplot(2,3,1); hold on;
hTime = gobjects(length(timeLegendIdx),1);
for i = 1:length(timeLegendIdx)
    t = timeLegendIdx(i);
    hTime(i) = plot(ringNumbers, meansplot_layer(:,t), 'o-', ...
        'Color', timeColors(t,:), 'LineWidth', 1);
end
title('Mean vs ring (all times)');
xlabel('Ring number');
ylabel('Mean Attenuation (mm^{-1})');
grid on;
legend(hTime, arrayfun(@(t) sprintf('t = %.1f min', timeMincount(t)), ...
    timeLegendIdx, 'UniformOutput', false), ...
    'Location','best');

% -- MEDIAN vs RING --
subplot(2,3,2); hold on;
hTime = gobjects(length(timeLegendIdx),1);
for i = 1:length(timeLegendIdx)
    t = timeLegendIdx(i);
    hTime(i) = plot(ringNumbers, medianplot_layer(:,t), 'o-', ...
        'Color', timeColors(t,:), 'LineWidth', 1);
end
title('Median vs ring (all times)');
xlabel('Ring number');
ylabel('Median Attenuation (mm^{-1})');
grid on;

% -- STD vs RING --
subplot(2,3,3); hold on;
hTime = gobjects(length(timeLegendIdx),1);
for i = 1:length(timeLegendIdx)
    t = timeLegendIdx(i);
    hTime(i) = plot(ringNumbers, stdplot_layer(:,t), 'o-', ...
        'Color', timeColors(t,:), 'LineWidth', 1);
end
title('Std vs ring (all times)');
xlabel('Ring number');
ylabel('Std of Attenuation (mm^{-1})');
grid on;

% -- MEAN vs TIME --
subplot(2,3,4); hold on;
hRing = gobjects(nBins,1);
for b = 1:nBins
    hRing(b) = plot(timeMincount, meansplot_layer(b,:), 'o-', ...
        'Color', ringColors(b,:), 'LineWidth', 1.5);
end
title('Mean vs time');
xlabel('Time (min)');
ylabel('Mean of Attenuation (mm^{-1})');
grid on;
legend(hRing, arrayfun(@(b) sprintf('Ring %d', b), 1:nBins, ...
    'UniformOutput', false), ...
    'Location','best');

% -- MEDIAN vs TIME --
subplot(2,3,5); hold on;
for b = 1:nBins
    plot(timeMincount, medianplot_layer(b,:), 'o-', ...
        'Color', ringColors(b,:), 'LineWidth', 1.5);
end
title('Median vs time');
xlabel('Time (min)');
ylabel('Median Attenuation (mm^{-1})');
grid on;

% -- STD vs TIME --
subplot(2,3,6); hold on;
for b = 1:nBins
    plot(timeMincount, stdplot_layer(b,:), 'o-', ...
        'Color', ringColors(b,:), 'LineWidth', 1.5);
end
title('Std vs time');
xlabel('Time (min)');
ylabel('Std of Attenuation (mm^{-1})');
grid on;



%% -------- TOTAL MEAN BIREFRINGENCE VS TIME --------

figure(3); clf; hold on;

nLayers = size(depthMean,2);
colors = parula(nLayers); 

for d = 1:nLayers
    plot(timeMincount, depthMean(:,d), ...
        'o-', ...
        'LineWidth', 1.8, ...
        'MarkerSize', 6, ...
        'Color', colors(d,:), ...
        'MarkerFaceColor', colors(d,:));
end

xlabel('Time (min)');
ylabel('Mean Attenuation (mm^{-1})');
legend(layerNames(1:nLayers), 'Location','best');
xlim([-10 145])
grid on;
set(gca,'FontSize',12,'LineWidth',1.2,'Box','off');


%% -------- TOTAL MEDIAN BIREFRINGENCE VS TIME --------

figure(4); clf; hold on;

nLayers = size(depthMean,2);
colors = parula(nLayers);  

for d = 1:nLayers
    plot(timeMincount, depthMedian(:,d), ...
        'o-', ...
        'LineWidth', 1.8, ...
        'MarkerSize', 6, ...
        'Color', colors(d,:), ...
        'MarkerFaceColor', colors(d,:));
end

xlabel('Time (min)');
ylabel('Median Attenuation (mm^{-1})');
xlim([-10 145])
legend(layerNames(1:nLayers), 'Location','best');
grid on;
set(gca,'FontSize',12,'LineWidth',1.2,'Box','off');

%% -------- TOTAL STD OF BIREFRINGENCE VS TIME --------

figure(5); clf; hold on;

nLayers = size(depthMean,2);
colors = parula(nLayers);  %ametrine(nLayers);

for d = 1:nLayers
    plot(timeMincount, depthSTD(:,d), ...
        'o-', ...
        'LineWidth', 1.8, ...
        'MarkerSize', 6, ...
        'Color', colors(d,:), ...
        'MarkerFaceColor', colors(d,:));
end

xlabel('Time (min)');
ylabel('STD of Attenuation (mm^{-1})');
xlim([-10 145])
legend(layerNames(1:nLayers), 'Location','best');
grid on;
set(gca,'FontSize',12,'LineWidth',1.2,'Box','off');



%% ------------------- SHOWING ALL MASKS ----------------------

ySlice = round(Ny_store/3);
figure('Color','w');
% GIF file
gifFile = fullfile(baseFolder,'Result','DepthMasks_Attenuation_Many_Layers_strain_corrected.gif');
for t = 1:nFiles
    
    clf;
    
    % Key change: tight layout
    tl = tiledlayout(1, nDepths, ...
        'TileSpacing','compact', ...
        'Padding','compact');
    
    mask = autoDepthMasks_all{t};
    
    for d = 1:nDepths
        
        nexttile;
        
        img = squeeze(mask(:, ySlice, :, d));
        
        imagesc(flipud(img));
        axis image;
        colormap(parula);
        caxis([0 1]);
        
        ax = gca;
        ax.YDir = 'normal';
        
        title(layerNames{d}, 'FontSize', 10);
        set(gca,'XTick',[],'YTick',[]);
        
        if d == 1
            ylabel('Depth');
        end
        xlabel('Lateral');
        
    end
    
    % Better title placement (less space than sgtitle)
    title(tl, ['Depth-normalized layers | t = ', num2str(t)], ...
        'FontSize', 12, 'FontWeight', 'bold');
    
    drawnow;
    
    % -------- GIF --------
    frame = getframe(gcf);
    im = frame2im(frame);
    [A,map] = rgb2ind(im,256);
    
    if t == 1
        imwrite(A,map,gifFile,'gif','LoopCount',Inf,'DelayTime',0.5);
    else
        imwrite(A,map,gifFile,'gif','WriteMode','append','DelayTime',0.5);
    end
    
end

%% ---------------- SAVE RESULTS ----------------

save(fullfile(baseFolder,'Result',['Attenuation_SC_final_thresh80_nBins_', num2str(nBins), '.mat']), ...
     'nBins','nTime','timeMincount','depthRanges_norm','layerNames','depthMean','depthMedian','depthSTD','meanpsvol','medianpsvol','stdpsvol','countpsvol');

fprintf('\nDone. Radial analysis complete.\n');