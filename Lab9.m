%% tire_stud_detector.m
% Detects metal studs on tires using image preprocessing and
% connected-component analysis (regionprops).
% Requires: Image Processing Toolbox
%
% Idea:
%   - The tire is DARK on a light background  -> tire mask
%   - Studs are small, BRIGHT, ROUND spots inside the tire
%     -> top-hat filter + threshold + shape filtering
%   - Many valid spots  -> STUDDED, few/none -> NON-STUDDED

clear; clc; close all;

imageFiles = {'studded_tire.jpg', 'summer_tire.jpg'};

% ---------------- Parameters (tune for your images) ----------------
targetWidth   = 600;   % every image is resized to this width -> same scale for all thresholds
tireThrScale  = 1.0;   % multiplier for Otsu threshold of the tire mask (lower = stricter)
minTireArea   = 5000;  % remove dark objects smaller than this (pixels)
edgeMargin    = 4;     % erode tire mask (px) to ignore bright glints on the tire edge
tophatRadius  = 6;     % slightly larger than a stud radius (px)
brightK       = 3.0;   % bright threshold = mean + brightK*std of top-hat inside tire
minBrightAbs  = 0.10;  % absolute minimum top-hat contrast (0..1)

minA    = 4;      % min area of a stud (px)
maxA    = 120;    % max area of a stud (px)
minCirc = 0.6;    % minimum circularity 4*pi*A/P^2
maxEcc  = 0.85;   % maximum eccentricity

minStudCount   = 10;  % decision: at least this many studs ...
minStudDensity = 2;   % ... or at least this many studs per 100,000 tire pixels

% ---------- 0) Find the image files ----------
% The images must be in MATLAB's Current Folder (see pwd) or on the path.
% If one is missing, a file dialog lets you pick it.
scriptFolder = fileparts(mfilename('fullpath'));
for i = 1:numel(imageFiles)
    f = imageFiles{i};
    if isfile(f)
        continue;                                              % found in current folder
    elseif ~isempty(scriptFolder) && isfile(fullfile(scriptFolder, f))
        imageFiles{i} = fullfile(scriptFolder, f);             % next to this script
    else
        [fn, fp] = uigetfile({'*.jpg;*.jpeg;*.png;*.bmp;*.tif', 'Images'}, ...
                             sprintf('Select image for "%s"', f));
        if isequal(fn, 0)
            error('No file selected for %s. Put the image in: %s', f, pwd);
        end
        imageFiles{i} = fullfile(fp, fn);
    end
end

for i = 1:numel(imageFiles)

    % ---------- 1) Read & resize ----------
    I = imread(imageFiles{i});
    I = imresize(I, targetWidth / size(I, 2));   % fixed width so sizes are comparable

    % ---------- 2) Convert to grayscale ----------
    if size(I, 3) == 3
        Igray = rgb2gray(I);
    else
        Igray = I;
    end
    Igray = im2double(Igray);

    % ---------- 3) Create tire mask ----------
    % Tire is darker than the white background -> Otsu threshold
    level    = graythresh(Igray) * tireThrScale;
    tireMask = Igray < level;
    tireMask = imfill(tireMask, 'holes');                 % fill tread grooves / studs
    tireMask = bwareaopen(tireMask, minTireArea);         % remove small dark objects
    tireMask = imclose(tireMask, strel('disk', 5));       % smooth the outline
    tireMask = bwareafilt(tireMask, 1);                   % keep the largest object (the tire)
    tireMask = imerode(tireMask, strel('disk', edgeMargin)); % ignore the bright rim edge
    tireArea = nnz(tireMask);

    % ---------- 4) Candidate studs ----------
    % Studs are small bright points INSIDE the tire.
    % Gaussian blur removes pixel noise, top-hat keeps only small bright
    % details (smaller than the structuring element) and removes uneven lighting.
    Iblur  = imgaussfilt(Igray, 1);
    Itop   = imtophat(Iblur, strel('disk', tophatRadius));
    vals   = Itop(tireMask);
    brightThr = max(minBrightAbs, mean(vals) + brightK * std(vals));

    cand = (Itop > brightThr) & tireMask;

    % ---------- 5) Clean the result (morphology) ----------
    cand = bwareaopen(cand, 3);                    % remove 1-2 pixel noise
    cand = imclose(cand, strel('disk', 1));        % join broken stud pixels
    cand = imfill(cand, 'holes');                  % solid blobs

    % ---------- 6) Connected components ----------
    CC    = bwconncomp(cand);
    stats = regionprops(CC, 'Area', 'Perimeter', 'Eccentricity', 'Centroid');

    % ---------- 7) Filter candidates ----------
    studMask  = false(size(cand));
    studCount = 0;
    centers   = zeros(0, 2);

    for k = 1:numel(stats)
        A = stats(k).Area;
        P = stats(k).Perimeter;
        if P > 0
            circ = min(4 * pi * A / P^2, 1);   % 1 = perfect circle
        else
            circ = 1;                          % single pixel / tiny blob
        end
        % very small blobs have unreliable perimeter -> relax circularity
        circOK = (A < 10) || (circ >= minCirc);

        if A >= minA && A <= maxA && circOK && stats(k).Eccentricity <= maxEcc
            studCount = studCount + 1;
            studMask(CC.PixelIdxList{k}) = true;
            centers(end+1, :) = stats(k).Centroid; %#ok<AGROW>
        end
    end

    % ---------- 8) Decision rule ----------
    density   = studCount / max(tireArea, 1) * 1e5;   % studs per 100,000 tire pixels
    isStudded = (studCount >= minStudCount) || (density >= minStudDensity && studCount >= 5);

    if isStudded, label = 'STUDDED TIRE'; else, label = 'NON-STUDDED TIRE'; end
    fprintf('%-20s  studs: %3d   density: %5.2f /1e5 px   -> %s\n', ...
            imageFiles{i}, studCount, density, label);

    % ---------- 9) Visualization ----------
    figure('Name', imageFiles{i}, 'Position', [100 100 1400 450]);

    subplot(1,3,1);
    imshow(I);
    title(sprintf('Input: %s', imageFiles{i}), 'Interpreter', 'none');

    subplot(1,3,2);
    imshow(cand); hold on;
    visboundaries(tireMask, 'Color', 'g', 'LineWidth', 0.5);
    title(sprintf('Candidate studs (binary), %d blobs', CC.NumObjects));

    subplot(1,3,3);
    imshow(I); hold on;
    if any(studMask(:))
        visboundaries(studMask, 'Color', 'r', 'LineWidth', 0.7);
        plot(centers(:,1), centers(:,2), 'yo', 'MarkerSize', 8, 'LineWidth', 1);
    end
    title(sprintf('%s (studs: %d)', label, studCount));
end