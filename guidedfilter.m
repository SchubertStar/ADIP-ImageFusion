function q = guidedfilter(I, p, r, eps)
% Native DIPimage implementation of the Guided Filter.
% I: Guidance image (dip_image)
% p: Filtering input image / weight map (dip_image)
% r: Window radius
% eps: Regularization parameter

    % Calculate actual window size from radius (size = 2r + 1)
    w = 2 * r + 1;
    window_size = [w, w];
    
    % The unif filter calculates the local mean directly,
    % bypassing the need to calculate 'N' and divide.
    mean_I = unif(I, window_size);
    mean_p = unif(p, window_size);
    mean_Ip = unif(I * p, window_size);
    
    % Calculate local covariance
    cov_Ip = mean_Ip - mean_I * mean_p;
    
    % Calculate local variance
    mean_II = unif(I * I, window_size);
    var_I = mean_II - mean_I * mean_I;
    
    % Calculate linear coefficients a and b
    a = cov_Ip / (var_I + eps);
    b = mean_p - a * mean_I;
    
    % Average the coefficients over the window
    mean_a = unif(a, window_size);
    mean_b = unif(b, window_size);
    
    % Final linear filtering
    q = mean_a * I + mean_b;
end