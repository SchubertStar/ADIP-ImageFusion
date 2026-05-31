function F = gff_fusion(I1, I2, r1, eps1, r2, eps2)

    % Two-scale decomposition 
    B1 = unif(I1, [31 31]);
    B2 = unif(I2, [31 31]);
    D1 = I1 - B1; % Detail Layer
    D2 = I2 - B2; % Detail Layer

    % Saliency measurement
    lap_kernel = [0 1 0; 1 -4 1; 0 1 0];
    L1 = abs(convolve(I1, lap_kernel));
    L2 = abs(convolve(I2, lap_kernel));
    
    S1 = gaussf(L1, 5);
    S2 = gaussf(L2, 5);

    %Initial binary weight map construction
    % Logical checks return binary images natively
    P1 = S1 >= S2;
    P2 = S2 > S1;

    % Weight map refinement via native Guided Filtering
    W1_B = guidedfilter(I1, P1, r1, eps1);
    W2_B = guidedfilter(I2, P2, r1, eps1);
    W1_D = guidedfilter(I1, P1, r2, eps2);
    W2_D = guidedfilter(I2, P2, r2, eps2);

    % Normalize weights
    sum_B = W1_B + W2_B;
    sum_D = W1_D + W2_D;
    W1_B = W1_B / sum_B; 
    W2_B = W2_B / sum_B;
    W1_D = W1_D / sum_D; 
    W2_D = W2_D / sum_D;

    % 6. Reconstruction
    B_fused = W1_B * B1 + W2_B * B2;
    D_fused = W1_D * D1 + W2_D * D2;
    
    F = B_fused + D_fused;
end