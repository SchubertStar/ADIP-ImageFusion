% Main deployment script for Image Fusion comparison.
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
% Reset and read the first pair
reset(pairedTrainDS);
firstPair = read(pairedTrainDS);

imgCT = firstPair{1};
imgMRI = firstPair{2};

% figure;
% subplot(1,2,1); imshow(imgCT); title('CT (Paired)');
% subplot(1,2,2); imshow(imgMRI); title('MRI (Paired)');

% Normalize to [0, 1]
I1 = im2double(imgCT);
I2 = im2double(imgMRI);

% Enforce grayscale and identical dimensions
if size(I1, 3) == 3, I1 = rgb2gray(I1); end
if size(I2, 3) == 3, I2 = rgb2gray(I2); end
I2 = imresize(I2, size(I1)); 

% 2. Execute Guided Filtering Fusion (GFF)
% Parameters referenced directly from S. Li et al. (Section IV.C)
r1 = 45; eps1 = 0.3;     % Base layer smoothing 
r2 = 7;  eps2 = 1e-6;    % Detail layer edge-preservation
fused_gff = gff_fusion(I1, I2, r1, eps1, r2, eps2);

% 3. Execute Wavelet Transform Fusion
% Using Daubechies 2 wavelet and a 3x3 local activity window
wname = 'db2';
window_size = 3;
fused_wavelet = wavelet_fusion(I1, I2, wname, window_size);

% 4. Objective Quality Assessment (SSIM)
% Extract the underlying double matrices from the dip_image outputs
fused_gff_dbl = double(fused_gff);
fused_wavelet_dbl = double(fused_wavelet);

% Built-in SSIM evaluates structural preservation against both sources
ssim_gff_CT = ssim(fused_gff_dbl, I1);
ssim_gff_MRI = ssim(fused_gff_dbl, I2);
score_gff = mean([ssim_gff_CT, ssim_gff_MRI]);

ssim_wav_CT = ssim(fused_wavelet_dbl, I1);
ssim_wav_MRI = ssim(fused_wavelet_dbl, I2);
score_wav = mean([ssim_wav_CT, ssim_wav_MRI]);

% 5. Visualization
figure('Name', 'Image Fusion Comparison', 'Position', [100, 100, 900, 700]);

% I1 and I2 are likely already doubles from your im2double step, 
% but we cast the fused outputs back to double for imshow compatibility.
subplot(2,2,1); imshow(I1); title('Source: CT');
subplot(2,2,2); imshow(I2); title('Source: MRI');

subplot(2,2,3); imshow(double(fused_gff)); 
title(sprintf('GFF Method\nAvg SSIM: %.4f', score_gff));

subplot(2,2,4); imshow(double(fused_wavelet)); 
title(sprintf('Wavelet Method\nAvg SSIM: %.4f', score_wav));