function optodes_out = dot_inv_transform_optodes(M, optodes)
% DOT_INV_TRANSFORM_OPTOES
% Apply affine transformation M (4x4) to all positions in optodes struct.
%
% Input:
%   M       - 4x4 affine matrix
%   optodes - struct with fields:
%                 fiducials.pos [Nf x 3]
%                 sources.pos   [Ns x 3]
%                 detectors.pos [Nd x 3]
%                 channels.pos  [Nc x 3]
%             (labels/probe passed through unchanged)
%
% Output:
%   optodes_out - transformed struct

    % Copy struct
    optodes_out = optodes;

    % Apply transform to each position field if present
    if isfield(optodes, 'fiducials') && isfield(optodes.fiducials,'pos')
        optodes_out.fiducials.pos = apply(M, optodes.fiducials.pos);
    end
    if isfield(optodes, 'sources') && isfield(optodes.sources,'pos')
        optodes_out.sources.pos = apply(M, optodes.sources.pos);
    end
    if isfield(optodes, 'detectors') && isfield(optodes.detectors,'pos')
        optodes_out.detectors.pos = apply(M, optodes.detectors.pos);
    end
    if isfield(optodes, 'channels') && isfield(optodes.channels,'pos')
        optodes_out.channels.pos = apply(M, optodes.channels.pos);
    end
end

% --- helper: apply 4x4 affine to Nx3 coordinates
function Y = apply(M, X)
    Xh = [double(X), ones(size(X,1),1)];  % N×4 homogeneous
    Yh = (M * Xh')';                      % N×4
    Y  = Yh(:,1:3);
end
