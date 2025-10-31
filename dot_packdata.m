function Y = dot_data_pack(Y,varargin)

% packages data in order nirs -> phys
%--------------------------------------------------------------------------
% check N contains all relevant fields


% check modality
%--------------------------------------------------------------------------
n = numel(varargin);
dot_struct_check(N, 'Y')
switch modality
    case 'nirs'

        [~,idx] = dot_getdata(Y,'modality','phys');

        if isempty(idx)
            Y.y         = N.y;
            Y.modality  = N.modality;
            Y.chnum     = N.chnum;
            Y.chlabel   = N.chlabel;
            Y.chtype    = N.chtype;
        else

        end

    case 'phys'

    case 'all'

end

