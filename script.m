clear; clc;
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
[firstPair, firstPairinfo] = read(pairedTrainDS);  % Read automatically looks through the datastore object sequentially i.e. no need for indexing from data object.
[secondPair, secondPairinfo] = read(pairedTrainDS);

imgCT1 = im2double(firstPair{1});
imgMRI1 = im2double(firstPair{2});
imgCT2 = im2double(secondPair{1});
imgMRI2 = im2double(secondPair{2});

figure;
subplot(2,2,1); imshow(imgCT1); title('CT1 (Paired)');
subplot(2,2,2); imshow(imgMRI2); title('MRI1 (Paired)');
subplot(2,2,3); imshow(imgCT2); title('CT2 (Paired)');
subplot(2,2,4); imshow(imgMRI2); title('MRI2 (Paired)');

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

% 4. Objective Quality Assessment (SSIM)
% Extract the underlying double matrices from the dip_image outputs
% fused_gff_dbl = double(fused_gff);
% fused_wavelet_dbl = double(fused_wavelet);
fused_gff = fused_gff;
fused_wavelet = fused_wavelet;

% Built-in SSIM evaluates structural preservation against both sources
% Evaluate structural preservation for GFF
ssim_gff_PET = errormeasure(fused_gff, I1, [], 'SSIM');
ssim_gff_MRI = errormeasure(fused_gff, I2, [], 'SSIM');
score_gff = mean([ssim_gff_PET, ssim_gff_MRI]);

% Evaluate structural preservation for Wavelet
ssim_wav_PET = errormeasure(fused_wavelet, I1, [], 'SSIM');
ssim_wav_MRI = errormeasure(fused_wavelet, I2, [], 'SSIM');
score_wav = mean([ssim_wav_PET, ssim_wav_MRI]);

% 5. Visualization
figure('Name', 'Image Fusion Comparison', 'Position', [100, 100, 900, 700]);

% I1 and I2 converted back to doubles, to make it compatable with matlab
% plotting:
subplot(2,2,1); imshow(double(I1)); title('Source: CT');
subplot(2,2,2); imshow(double(I2)); title('Source: MRI');

subplot(2,2,3); imshow(double(fused_gff)); 
title(sprintf('GFF Method\nAvg SSIM: %.4f', score_gff));

subplot(2,2,4); imshow(double(fused_wavelet)); 
title(sprintf('Wavelet Method\nAvg SSIM: %.4f', score_wav));

%% PET-MRI (Color and Greyscale)
clear; clc;
% Load and preprocess data
baseDir = fullfile('Harvard-Medical-Image-Fusion-Datasets', 'MyDatasets', 'PET-MRI', 'train');
ctDir = fullfile(baseDir, 'PET');
mriDir = fullfile(baseDir, 'MRI');

imdsPET = imageDatastore(ctDir);
imdsMRI = imageDatastore(mriDir);

% Sort files to guarantee matching names align correctly
imdsPET.Files = sort(imdsPET.Files);
imdsMRI.Files = sort(imdsMRI.Files);

% Combine for synchronized reading
pairedTrainDS = combine(imdsPET, imdsMRI);

% --- Verification --- 
[firstPair, firstPairinfo] = read(pairedTrainDS);  % Read automatically looks through the datastore object sequentially i.e. no need for indexing from data object.
[secondPair, secondPairinfo] = read(pairedTrainDS);

imgPET1 = im2double(firstPair{1});
imgMRI1 = im2double(firstPair{2});
imgPET2 = im2double(secondPair{1});
imgMRI2 = im2double(secondPair{2});

figure;
subplot(2,2,1); imshow(imgPET1); title('PET1 (Paired)');
subplot(2,2,2); imshow(imgMRI2); title('MRI1 (Paired)');
subplot(2,2,3); imshow(imgPET2); title('PET2 (Paired)');
subplot(2,2,4); imshow(imgMRI2); title('MRI2 (Paired)');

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

% Post-fusion reconstruction of color images
fused_gff = cat(3, fused_gff, ycbcrPET1(:,:,2), ycbcrPET1(:,:,3));
fused_gff_rgb = ycbcr2rgb(double(fused_gff));

fused_wavelet = cat(3, fused_wavelet, ycbcrPET1(:,:,2), ycbcrPET1(:,:,3));
fused_wavelet_rgb = ycbcr2rgb(double(fused_wavelet));

% Objective Quality Assessment (SSIM)
% Built-in SSIM evaluates structural preservation against both sources
% Evaluate structural preservation for GFF
ssim_gff_PET = errormeasure(rgb2gray(fused_gff_rgb), lumPET1, [], 'SSIM');
ssim_gff_MRI = errormeasure(rgb2gray(fused_gff_rgb), I2, [], 'SSIM');
score_gff = mean([ssim_gff_PET, ssim_gff_MRI]);

% Evaluate structural preservation for Wavelet
ssim_wav_PET = errormeasure(rgb2gray(fused_wavelet_rgb), lumPET1, [], 'SSIM');
ssim_wav_MRI = errormeasure(rgb2gray(fused_wavelet_rgb), I2, [], 'SSIM');
score_wav = mean([ssim_wav_PET, ssim_wav_MRI]);

% Visualization
figure('Name', 'Image Fusion Comparison', 'Position', [100, 100, 900, 700]);

% I1 and I2 converted back to doubles, to make it compatable with matlab
% plotting:
subplot(2,2,1); imshow(imgPET1); title('Source: CT');
subplot(2,2,2); imshow(double(I2)); title('Source: MRI');

subplot(2,2,3); imshow(fused_gff_rgb); 
title(sprintf('GFF Method\nAvg SSIM: %.4f', score_gff));

subplot(2,2,4); imshow(fused_wavelet_rgb); 
title(sprintf('Wavelet Method\nAvg SSIM: %.4f', score_wav));
