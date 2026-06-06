clear; clc; close all;

%% MRI AND CT (Full GreyScale)
clear; clc;

% Load and preprocess data
baseDir = fullfile('Harvard-Medical-Image-Fusion-Datasets', 'MyDatasets', 'CT-MRI', 'train');
ctDir = fullfile(baseDir, 'CT');
mriDir = fullfile(baseDir, 'MRI');

imdsCT = imageDatastore(ctDir);
imdsMRI = imageDatastore(mriDir);

% Sort files to guarantee matching names align correctly
imdsCT.Files = sort(imdsCT.Files);
imdsMRI.Files = sort(imdsMRI.Files);

% Combine for synchronized reading
pairedTrainDS = combine(imdsCT, imdsMRI);

% --- Verification ---
[firstPair, firstPairinfo] = read(pairedTrainDS);
[secondPair, secondPairinfo] = read(pairedTrainDS);

imgCT1 = im2double(firstPair{1});
imgMRI1 = im2double(firstPair{2});
imgCT2 = im2double(secondPair{1});
imgMRI2 = im2double(secondPair{2});

figure('Name','CT-MRI Input Verification','Color','w','Position',[100,100,800,650]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

nexttile; imshow(imgCT1,[]); title('CT 1','FontWeight','bold');
nexttile; imshow(imgMRI1,[]); title('MRI 1','FontWeight','bold');
nexttile; imshow(imgCT2,[]); title('CT 2','FontWeight','bold');
nexttile; imshow(imgMRI2,[]); title('MRI 2','FontWeight','bold');

%%

if size(imgCT1, 3) == 3, imgCT1 = rgb2gray(imgCT1); end
if size(imgCT2, 3) == 3, imgCT2 = rgb2gray(imgCT2); end
imgCT2 = imresize(imgCT2, size(imgCT1));

I1 = dip_image(imgCT1);
I2 = dip_image(imgMRI1);

% 2. Execute Guided Filtering Fusion (GFF)
% Parameters referenced directly from S. Li et al. (Section IV.C)
% Entirely as DIPimage objects
r1 = 45; eps1 = 0.3;     % Base layer smoothing
r2 = 7;  eps2 = 1e-6;    % Detail layer edge-preservation
fused_gff = gff_fusion(I1, I2, r1, eps1, r2, eps2);

% 3. Execute Wavelet Transform Fusion
% Using Daubechies 2 wavelet and a 3x3 local activity window
% Entirely as DOUBLE object
wname = 'db2';
window_size = 3;
fused_wavelet = wavelet_fusion(I1, I2, wname, window_size);

% 3b. Execute MATLAB built-in wavelet image fusion command
level = 2;
fused_wfusimg = wfusimg(double(I1), double(I2), wname, level, 'max', 'max');

% 4. Objective Quality Assessment (SSIM)
fused_gff = fused_gff;
fused_wavelet = fused_wavelet;

% Built-in SSIM evaluates structural preservation against both sources
% Evaluate structural preservation for GFF
ssim_gff_CT = errormeasure(fused_gff, I1, [], 'SSIM');
ssim_gff_MRI = errormeasure(fused_gff, I2, [], 'SSIM');
score_gff = mean([ssim_gff_CT, ssim_gff_MRI]);

% Evaluate structural preservation for Wavelet
ssim_wav_CT = errormeasure(fused_wavelet, I1, [], 'SSIM');
ssim_wav_MRI = errormeasure(fused_wavelet, I2, [], 'SSIM');
score_wav = mean([ssim_wav_CT, ssim_wav_MRI]);

% Evaluate structural preservation for MATLAB wfusimg
ssim_wfus_CT = errormeasure(dip_image(fused_wfusimg), I1, [], 'SSIM');
ssim_wfus_MRI = errormeasure(dip_image(fused_wfusimg), I2, [], 'SSIM');
score_wfus = mean([ssim_wfus_CT, ssim_wfus_MRI]);

% Objective Quality Assessment (Mutual Information)
% MI evaluates the amount of shared information between the fused image
% and each source image.
mi_gff_CT = errormeasure(fused_gff, I1, [], 'MutualInformation');
mi_gff_MRI = errormeasure(fused_gff, I2, [], 'MutualInformation');
score_mi_gff = mean([mi_gff_CT, mi_gff_MRI]);

mi_wav_CT = errormeasure(fused_wavelet, I1, [], 'MutualInformation');
mi_wav_MRI = errormeasure(fused_wavelet, I2, [], 'MutualInformation');
score_mi_wav = mean([mi_wav_CT, mi_wav_MRI]);

mi_wfus_CT = errormeasure(dip_image(fused_wfusimg), I1, [], 'MutualInformation');
mi_wfus_MRI = errormeasure(dip_image(fused_wfusimg), I2, [], 'MutualInformation');
score_mi_wfus = mean([mi_wfus_CT, mi_wfus_MRI]);

% 5. Visualization for report
figure('Name','CT-MRI Image Fusion Comparison','Color','w','Position',[100,100,1300,750]);
tiledlayout(2,3,'Padding','compact','TileSpacing','compact');

nexttile;
imshow(double(I1),[]);
title('Source CT','FontWeight','bold');

nexttile;
imshow(double(I2),[]);
title('Source MRI','FontWeight','bold');

nexttile;
axis off;
text(0.05,0.75,'CT-MRI Fusion','FontSize',18,'FontWeight','bold');
text(0.05,0.55,sprintf('Wavelet: %s, Level: %d', wname, level),'FontSize',12);
text(0.05,0.40,'Metrics: average SSIM and MI w.r.t. both sources','FontSize',12);

nexttile;
imshow(double(fused_gff),[]);
title(sprintf('Guided Filtering Fusion\nSSIM = %.4f | MI = %.4f', ...
    score_gff, score_mi_gff),'FontWeight','bold');

nexttile;
imshow(double(fused_wavelet),[]);
title(sprintf('Implemented Wavelet Fusion\nSSIM = %.4f | MI = %.4f', ...
    score_wav, score_mi_wav),'FontWeight','bold');

nexttile;
imshow(fused_wfusimg,[]);
title(sprintf('MATLAB wfusimg Baseline\nSSIM = %.4f | MI = %.4f', ...
    score_wfus, score_mi_wfus),'FontWeight','bold');

saveas(gcf,'results_CT_MRI_report.png');

%% PET-MRI (Color and Greyscale)
clear; clc;

% Load and preprocess data
baseDir = fullfile('Harvard-Medical-Image-Fusion-Datasets', 'MyDatasets', 'PET-MRI', 'train');
petDir = fullfile(baseDir, 'PET');
mriDir = fullfile(baseDir, 'MRI');

imdsPET = imageDatastore(petDir);
imdsMRI = imageDatastore(mriDir);

% Sort files to guarantee matching names align correctly
imdsPET.Files = sort(imdsPET.Files);
imdsMRI.Files = sort(imdsMRI.Files);

% Combine for synchronized reading
pairedTrainDS = combine(imdsPET, imdsMRI);

% --- Verification ---
[firstPair, firstPairinfo] = read(pairedTrainDS);
[secondPair, secondPairinfo] = read(pairedTrainDS);

imgPET1 = im2double(firstPair{1});
imgMRI1 = im2double(firstPair{2});
imgPET2 = im2double(secondPair{1});
imgMRI2 = im2double(secondPair{2});

figure('Name','PET-MRI Input Verification','Color','w','Position',[100,100,800,650]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

nexttile; imshow(imgPET1,[]); title('PET 1','FontWeight','bold');
nexttile; imshow(imgMRI1,[]); title('MRI 1','FontWeight','bold');
nexttile; imshow(imgPET2,[]); title('PET 2','FontWeight','bold');
nexttile; imshow(imgMRI2,[]); title('MRI 2','FontWeight','bold');

%%

if size(imgPET1, 3) == 3, ycbcrPET1 = rgb2ycbcr(imgPET1); end
if size(imgPET2, 3) == 3, ycbcrPET2 = rgb2ycbcr(imgPET2); end

% imgPET = [lum, Cb, Cr] <-- ycbcr channels for later indexing
lumPET1 = ycbcrPET1(:,:,1);
lumPET2 = ycbcrPET2(:,:,1);
lumPET2 = imresize(lumPET2(:,:,1), size(lumPET1(:,:,1)));

I1 = dip_image(lumPET1);
I2 = dip_image(imgMRI1);

% Execute Guided Filtering Fusion (GFF)
% Parameters referenced directly from S. Li et al. (Section IV.C)
r1 = 45; eps1 = 0.3;     % Base layer smoothing
r2 = 7;  eps2 = 1e-6;    % Detail layer edge-preservation
fused_gff = gff_fusion(I1, I2, r1, eps1, r2, eps2);

% Execute Wavelet Transform Fusion
% Using Daubechies 2 wavelet and a 3x3 local activity window
% Entirely as DOUBLE object
wname = 'db2';
window_size = 3;
fused_wavelet = wavelet_fusion(I1, I2, wname, window_size);

% Execute MATLAB built-in wavelet image fusion command
level = 2;
fused_wfusimg = wfusimg(double(I1), double(I2), wname, level, 'max', 'max');

% Post-fusion reconstruction of color images
fused_gff = cat(3, fused_gff, ycbcrPET1(:,:,2), ycbcrPET1(:,:,3));
fused_gff_rgb = ycbcr2rgb(double(fused_gff));

fused_wavelet = cat(3, fused_wavelet, ycbcrPET1(:,:,2), ycbcrPET1(:,:,3));
fused_wavelet_rgb = ycbcr2rgb(double(fused_wavelet));

fused_wfusimg_ycbcr = cat(3, fused_wfusimg, ycbcrPET1(:,:,2), ycbcrPET1(:,:,3));
fused_wfusimg_rgb = ycbcr2rgb(double(fused_wfusimg_ycbcr));

% Objective Quality Assessment (SSIM)
% Built-in SSIM evaluates structural preservation against both sources
ssim_gff_PET = errormeasure(rgb2gray(fused_gff_rgb), lumPET1, [], 'SSIM');
ssim_gff_MRI = errormeasure(rgb2gray(fused_gff_rgb), I2, [], 'SSIM');
score_gff = mean([ssim_gff_PET, ssim_gff_MRI]);

ssim_wav_PET = errormeasure(rgb2gray(fused_wavelet_rgb), lumPET1, [], 'SSIM');
ssim_wav_MRI = errormeasure(rgb2gray(fused_wavelet_rgb), I2, [], 'SSIM');
score_wav = mean([ssim_wav_PET, ssim_wav_MRI]);

ssim_wfus_PET = errormeasure(rgb2gray(fused_wfusimg_rgb), lumPET1, [], 'SSIM');
ssim_wfus_MRI = errormeasure(rgb2gray(fused_wfusimg_rgb), I2, [], 'SSIM');
score_wfus = mean([ssim_wfus_PET, ssim_wfus_MRI]);

% Objective Quality Assessment (Mutual Information)
mi_gff_PET = errormeasure(rgb2gray(fused_gff_rgb), lumPET1, [], 'MutualInformation');
mi_gff_MRI = errormeasure(rgb2gray(fused_gff_rgb), I2, [], 'MutualInformation');
score_mi_gff = mean([mi_gff_PET, mi_gff_MRI]);

mi_wav_PET = errormeasure(rgb2gray(fused_wavelet_rgb), lumPET1, [], 'MutualInformation');
mi_wav_MRI = errormeasure(rgb2gray(fused_wavelet_rgb), I2, [], 'MutualInformation');
score_mi_wav = mean([mi_wav_PET, mi_wav_MRI]);

mi_wfus_PET = errormeasure(rgb2gray(fused_wfusimg_rgb), lumPET1, [], 'MutualInformation');
mi_wfus_MRI = errormeasure(rgb2gray(fused_wfusimg_rgb), I2, [], 'MutualInformation');
score_mi_wfus = mean([mi_wfus_PET, mi_wfus_MRI]);

% Visualization for report
figure('Name','PET-MRI Image Fusion Comparison','Color','w','Position',[100,100,1300,750]);
tiledlayout(2,3,'Padding','compact','TileSpacing','compact');

nexttile;
imshow(imgPET1,[]);
title('Source PET-FDG','FontWeight','bold');

nexttile;
imshow(double(I2),[]);
title('Source MRI','FontWeight','bold');

nexttile;
axis off;
text(0.05,0.75,'PET-MRI Fusion','FontSize',18,'FontWeight','bold');
text(0.05,0.55,sprintf('Wavelet: %s, Level: %d', wname, level),'FontSize',12);
text(0.05,0.40,'PET color is reconstructed using PET chrominance channels.','FontSize',12);
text(0.05,0.25,'Metrics: average SSIM and MI w.r.t. both sources.','FontSize',12);

nexttile;
imshow(fused_gff_rgb,[]);
title(sprintf('Guided Filtering Fusion\nSSIM = %.4f | MI = %.4f', ...
    score_gff, score_mi_gff),'FontWeight','bold');

nexttile;
imshow(fused_wavelet_rgb,[]);
title(sprintf('Implemented Wavelet Fusion\nSSIM = %.4f | MI = %.4f', ...
    score_wav, score_mi_wav),'FontWeight','bold');

nexttile;
imshow(fused_wfusimg_rgb,[]);
title(sprintf('MATLAB wfusimg Baseline\nSSIM = %.4f | MI = %.4f', ...
    score_wfus, score_mi_wfus),'FontWeight','bold');

saveas(gcf,'results_PET_MRI_report.png');