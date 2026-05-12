function D_fused = fuse_detail(D1, D2, window_size)
% Compares detail coefficients. Uses DIPimage maxf for area activity 
% and a uniform filter for majority-based consistency verification.

    % Wrap detail arrays into DIPimage objects
    dip_D1 = dip_image(D1);
    dip_D2 = dip_image(D2);
    
    % Area-based activity: maximum absolute value in a rectangular window
    act1 = maxf(abs(dip_D1), window_size, 'rectangular');
    act2 = maxf(abs(dip_D2), window_size, 'rectangular');

    % Initial binary decision map (evaluates as a native dip_image logical)
    dip_map = act1 >= act2;

    % Consistency verification: equivalent to bwmorph 'majority'
    % If the local 3x3 mean is strictly greater than 0.5, the majority is 1.
    dip_map_clean = unif(dip_map, 3) > 0.5;
    
    % Convert clean map back to a standard MATLAB logical array for indexing
    map_clean = logical(dip_map_clean);

    % Select coefficients based on the cleaned binary map
    D_fused = zeros(size(D1));
    D_fused(map_clean) = D1(map_clean);
    D_fused(~map_clean) = D2(~map_clean);
end