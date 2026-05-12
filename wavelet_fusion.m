function F = wavelet_fusion(I1, I2, wname, window_size)
% Fuses two images using DWT. Evaluates activity and consistency natively
% using DIPimage, while keeping DWT/iDWT calls compatible with standard doubles.
% Output is a dip_image object.

    % Ensure inputs are standard doubles for the Wavelet Toolbox
    I1_dbl = double(I1);
    I2_dbl = double(I2);

    % Wavelet decomposition
    [cA1, cH1, cV1, cD1] = dwt2(I1_dbl, wname);
    [cA2, cH2, cV2, cD2] = dwt2(I2_dbl, wname);

    % Base approximation layer (averaging)
    cA_fused = (cA1 + cA2) / 2;

    % Fuse detail layers
    cH_fused = fuse_detail(cH1, cH2, window_size);
    cV_fused = fuse_detail(cV1, cV2, window_size);
    cD_fused = fuse_detail(cD1, cD2, window_size);

    % Wavelet reconstruction
    F_dbl = idwt2(cA_fused, cH_fused, cV_fused, cD_fused, wname);
    
    % Match original dimensions
    F_dbl = F_dbl(1:size(I1_dbl,1), 1:size(I1_dbl,2));
    
    % Cast final output to dip_image
    F = dip_image(F_dbl);
end