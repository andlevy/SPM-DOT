function [cmap, idx_thr] = dot_glm_results_cmap(kind, thr, clim, n)
%DOT_GLM_RESULTS_CMAP  Greyscale below threshold, colour above.
% FORMAT: [cmap, idx_thr] = dot_glm_results_cmap(kind, thr, clim, n)
%
% kind : 'one-sided' | 'two-sided'
% thr  : threshold in data units (e.g., BF10=3 or logBF=1.1)
% clim : [vmin vmax] used for caxis scaling
% n    : total number of colours in the map (default 256)
%
% Returns
%   cmap     : n x 3 colormap; greyscale below thr, colour above thr
%              (HOT for one-sided, TURBO for two-sided)
%   idx_thr  : integer index in 1..n where the split occurs
%
% Notes
% - Assumes your CData is on the same scale as clim (e.g., BF10 ≥ 0).
% - For logBF that can be negative, choose clim accordingly; the split still
%   occurs at the specified thr.

    if nargin < 4 || isempty(n), n = 256; end
    validatestring(kind, {'one-sided','two-sided'}, mfilename, 'kind');
    if numel(clim) ~= 2 || clim(2) <= clim(1)
        error('clim must be [vmin vmax] with vmax>vmin.');
    end
    if thr <= clim(1), idx_thr = 1;
    elseif thr >= clim(2), idx_thr = n;
    else
        idx_thr = 1 + round( (thr - clim(1)) / (clim(2) - clim(1)) * (n-1) );
    end

    % Greyscale block (lighter greys, not pure black)
    n_g = max(1, idx_thr);
    g   = linspace(0.85, 0.4, n_g).';    % light→mid grey
    grey_block = [g g g];

    % Colour block
    n_c = max(1, n - n_g);
    switch lower(kind)
        case 'one-sided'
            col_block = hot(n_c);        % sequential HOT for supra-threshold
        case 'two-sided'
            if exist('turbo','file') == 2
                col_block = turbo(n_c);  % MATLAB's TURBO if available
            else
                % Fallback: approximate turbo via parula (keeps code portable)
                col_block = parula(n_c);
            end
    end

    % Concatenate, ensure exact length n
    cmap = [grey_block; col_block];
    if size(cmap,1) > n, cmap = cmap(1:n,:); end
end
