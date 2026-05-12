function F = gff_fusion(I1, I2, r1, eps1, r2, eps2)
% Fuses two registered images using Guided Filtering natively in DIPimage.

    % 1. Convert input arrays to DIPimage objects
    dip_I1 = dip_image(I1);
    dip_I2 = dip_image(I2);

    % 2. Two-scale decomposition 
    dip_B1 = unif(dip_I1, [31 31]);
    dip_B2 = unif(dip_I2, [31 31]);
    dip_D1 = dip_I1 - dip_B1;
    dip_D2 = dip_I2 - dip_B2;

    % 3. Saliency measurement
    lap_kernel = dip_image([0 1 0; 1 -4 1; 0 1 0]);
    dip_L1 = abs(convolve(dip_I1, lap_kernel));
    dip_L2 = abs(convolve(dip_I2, lap_kernel));
    
    dip_S1 = gaussf(dip_L1, 5);
    dip_S2 = gaussf(dip_L2, 5);

    % 4. Initial binary weight map construction
    % Logical checks return binary dip_images natively
    dip_P1 = dip_S1 >= dip_S2;
    dip_P2 = dip_S2 > dip_S1;

    % 5. Weight map refinement via native Guided Filtering
    dip_W1_B = guidedfilter(dip_I1, dip_P1, r1, eps1);
    dip_W2_B = guidedfilter(dip_I2, dip_P2, r1, eps1);
    dip_W1_D = guidedfilter(dip_I1, dip_P1, r2, eps2);
    dip_W2_D = guidedfilter(dip_I2, dip_P2, r2, eps2);

    % Normalize weights
    sum_B = dip_W1_B + dip_W2_B;
    sum_D = dip_W1_D + dip_W2_D;
    dip_W1_B = dip_W1_B / sum_B; 
    dip_W2_B = dip_W2_B / sum_B;
    dip_W1_D = dip_W1_D / sum_D; 
    dip_W2_D = dip_W2_D / sum_D;

    % 6. Reconstruction
    dip_B_fused = dip_W1_B * dip_B1 + dip_W2_B * dip_B2;
    dip_D_fused = dip_W1_D * dip_D1 + dip_W2_D * dip_D2;
    
    F = dip_B_fused + dip_D_fused;
end