function [x,xlabels] = dot_transform(S,y)

% dot_transform - Apply preprocessing/transform to input signal(s)
%
% FORMAT: [x, xlabels] = dot_transform(S,y)
%
% Inputs:
%   S                  - Settings structure with fields depending on method:
%       .method        - Transform method (string). Options:
%                          'svd'       : SVD, requires S.nmodes (number of modes)
%                          'retroicor' : Cardiac phase regressors, requires S.order
%                          'conv'      : Convolution with basis function:
%                                          .basis  = 'crf' | 'rrf'
%                                          .tau    = vector of delays
%                                          .rt     = sample interval (s)
%                          'demean'    : Mean removal
%                          'zscore'    : Z-score normalisation
%                          'none'      : Return input unchanged
%   y                  - Input time series (T × N)
%
% Outputs:
%   x                  - Transformed time series
%   xlabels            - Labels for each regressor/column
%
% Notes:
%   - 'svd' applies SVD across channels and returns first nmodes components.
%   - 'retroicor' generates sin/cos regressors for physiological noise.
%   - 'conv' convolves the signal with canonical basis functions at delays tau.
%   - 'demean' and 'zscore' are simple normalisations.


x = []; xlabels = {};

for s = 1:numel(S)
switch S.method
    case 'svd'

        y         = y - mean(y);
        [u,s,v]   = spm_svd(y);
        x         = u(:,1:S.nmodes);
        xlabels   = sprintfc(['component_mode_%i'],1:S.nmodes);

    case 'retroicor'

        x       = zeros(size(y,1),S.order);
        xlabels = {};
        for i = 1:S.order
            x(:,2*i-1)      = cos(i*y);
            x(:,2*i)        = sin(i*y);
            xlabels{2*i-1}  = sprintf('retroicor_cos_%i',i);
            xlabels{2*i}    = sprintf('retroicor_sin_%i',i);
        end

        x(find(isnan(x))) = 0;

    case 'conv'

        dt      = S.rt;

        switch S.basis

            case 'crf'

                basis = @(t,tau) (t>tau).*...
                ( .6*(t-tau).^2.7.*exp(-(t-tau)/1.6)-...
                16/sqrt(2*pi*9).*...
                exp(-1/2.*(t-tau)-12).^2/9);

                t     = 0:dt:30;

            case 'rrf'

                basis   =  @(t, tau) (t>tau).*...
                (.6*(t-tau).^2.1.*exp(-(t-tau)/1.6)-...
                .0023*(t-tau).^3.54.*...
                exp(-(t-tau)/4.25));

                t       = 0:dt:60;  % seconds

        end
        y       = y - mean(y);
        y       = y / max(abs(y));
        pad     = mean(y);
        
        x       = [];
        xlabels = {};
        for i = 1:length(S.tau)

            bf         = basis(t,S.tau(i));
            bf         = bf ./ max(abs(bf));
            y_pad      = [pad * ones(length(bf)-1, 1); y(:)];
            tmp        = conv(y_pad, bf, 'valid');
            tmp        = reshape(tmp, size(y));
            tmp        = tmp /max(abs(tmp));
            x          = [x tmp(:)];
            xlabels{i} = sprintf('convolution(%s)_tau_%.1d',S.basis,S.tau(i));

        end

    case 'demean'

        x       = y - mean(y,1);
        xlabels = {'demean'};

    case 'zscore'

        x       = (y - mean(y,1))./std(y,1);
        xlabels = {'zscore'};

    case 'none'

        x          = y;
        xlabels    = {'none'};

end
end
