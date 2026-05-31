function D_fused = fuse_detail(D1, D2, window_size)
% Applies area-based selection and consistency verification to a detail band.
    
    % Calculate local area activity (maximum absolute value in window)
    act1 = ordfilt2(abs(D1), window_size^2, ones(window_size));
    act2 = ordfilt2(abs(D2), window_size^2, ones(window_size));

    % Initial maximum selection map
    map = act1 >= act2;

    % Consistency verification (majority filter)
    map_clean = bwmorph(map, 'majority');
    
    % Coefficient selection
    D_fused = zeros(size(D1));
    D_fused(map_clean) = D1(map_clean);
    D_fused(~map_clean) = D2(~map_clean);
end