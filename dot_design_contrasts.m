function con = spm_design_contrasts(SPM)
% Make contrasts for one, two or three-way ANOVAs, plus simple and cell effects
% FORMAT con = spm_design_contrasts(SPM)
% SPM           - SPM structure
%
% con           - structure array of contrasts with fields
%   con(i).c    - Contrast matrix (rows => effects; multirow => F-contrast)
%   con(i).name - Name
%__________________________________________________________________________
% Uses spm_make_contrasts for average, main effects and interactions.
% Adds:
%   - Simple effects: adjacent pairwise differences (1 and -1 only)
%     A within each level of B,(C); B within each level of A,(C); etc
%   - Cell effects: one-hot per cell (1 at that cell, 0 elsewhere)
% Assumes factor 1 varies fastest in the condition ordering.

% Only relevant if factorial design has been specified
%--------------------------------------------------------------------------
if isempty(SPM.factor), con = []; return; end

nf   = numel(SPM.factor);
kf   = [SPM.factor.levels];

% Base SPM contrasts in condition space
%--------------------------------------------------------------------------
icon_base = spm_make_contrasts(kf);
n_base    = numel(icon_base);
if ~n_base, con = []; return; end

% Extra contrasts defined with pure 1 and -1 (simple) and one-hot (cell)
%--------------------------------------------------------------------------
icon_extra = make_simple_and_cell(kf, SPM);

icon     = spm_cat_struct(icon_base,icon_extra);
ncon    = numel(icon);

% Expand for basis functions
%--------------------------------------------------------------------------
try
    nbases = SPM.xBF.order;
catch
    nbases = 1; % second-level designs
end
con = struct('c', cell(1,ncon), 'name', cell(1,ncon));
for i = 1:ncon
    con(i).c = kron(icon(i).c, eye(nbases));
end

% First-level: handle parametric modulators and multi-sessions
%--------------------------------------------------------------------------
if isfield(SPM,'Sess')
    nsess = numel(SPM.Sess);
    conds = numel(SPM.Sess(1).U);

    % Pad parametric modulators
    for i = 1:ncon
        nr    = size(con(i).c,1);
        col   = 1;
        block = [];
        for cc = 1:conds
            block = [block, con(i).c(:, col:col+nbases-1)]; %#ok<AGROW>
            pmcols = 0;
            if isfield(SPM.Sess(1).U(cc),'P') && ~isempty(SPM.Sess(1).U(cc).P)
                if isfield(SPM.Sess(1).U(cc).P,'h')
                    pmcols = sum([SPM.Sess(1).U(cc).P.h]);
                end
            end
            block = [block, zeros(nr, pmcols)]; %#ok<AGROW>
            col   = col + nbases;
        end
        con(i).c = block;
    end

    % Replicate per session (assumes identical condition order)
    if nsess > 1
        covs = zeros(1,nsess);
        for s = 1:nsess
            if numel(SPM.Sess(s).U) ~= conds
                error('Number of conditions must be same in all sessions');
            end
            covs(s) = size(SPM.Sess(s).C.C,2);
        end
        for i = 1:ncon
            nr = size(con(i).c,1);
            c1 = [con(i).c zeros(nr, covs(1))];
            for s = 2:nsess
                c1 = [c1 con(i).c zeros(nr, covs(s))]; %#ok<AGROW>
            end
            con(i).c = c1;
        end
    end

    % Pad to full design width
    k = size(SPM.xX.X,2);
    for i = 1:ncon
        con(i).c(:, end+1:k) = 0;
    end
end

% Name the base contrasts (as in spm_make_contrasts)
%--------------------------------------------------------------------------
con(1).name = 'Average effect of condition';
con(2).name = ['Main effect of ', SPM.factor(1).name];
if nf > 1
    con(3).name = ['Main effect of ', SPM.factor(2).name];
    con(4).name = ['Interaction: ', SPM.factor(1).name, ' x ', SPM.factor(2).name];
end
if nf > 2
    con(5).name = ['Main effect of ', SPM.factor(3).name];
    con(6).name = ['Interaction: ', SPM.factor(1).name, ' x ', SPM.factor(3).name];
    con(7).name = ['Interaction: ', SPM.factor(2).name, ' x ', SPM.factor(3).name];
    con(8).name = ['Interaction: ', SPM.factor(1).name, ' x ', SPM.factor(2).name, ' x ', SPM.factor(3).name];
end



% % Name the added contrasts
% %------------------------------------------------------------------------
n_base = find(cellfun(@isempty,{con.name}),1)-1;
for i = 1:numel(icon_extra)
    con(n_base + i).name = icon_extra(i).name;
end

end % main

%==========================================================================
function [icons, names] = make_simple_and_cell(kf, SPM)
% Simple effects: adjacent pairwise rows (1 and -1) within slices
% Cell effects: one-hot per cell (1 for that cell, 0 elsewhere)

nf      = numel(kf);
Ncells  = prod(kf);
icons   = struct('c', {});
names   = {};

% Factor names
fname = cell(1, nf);
for i = 1:nf
    if isfield(SPM.factor(i),'name') && ~isempty(SPM.factor(i).name)
        fname{i} = SPM.factor(i).name;
    else
        fname{i} = sprintf('Factor%d', i);
    end
end

% Helper: adjacent pairwise differences matrix (k-1) x k
pairRows = @(k) localPairRows(k);

switch nf
    case 1
        k1 = kf(1);

        % Simple effect of A (adjacent pairs)
        if k1 > 1
            R = pairRows(k1);                  % (k1-1) x k1, entries {0,1,-1}
            C = zeros(k1-1, Ncells);           % Ncells == k1 here
            C(:, 1:k1) = R;
            icons(end+1).c = C; %#ok<AGROW>
            icons(end).name  = sprintf('Simple effect of %s (adjacent pairs)', fname{1}); %#ok<AGROW>
        end

        % Cell effects: one-hot per level
        for a = 1:k1
            v = zeros(1, Ncells);
            v(a) = 1;
            icons(end+1).c = v; %#ok<AGROW>
            icons(end).name  = sprintf('Cell: %s=%d', fname{1}, a); %#ok<AGROW>
        end

    case 2
        k1 = kf(1); k2 = kf(2);
        R1 = pairRows(k1);
        R2 = pairRows(k2);

        % A within each level of B
        for b = 1:k2
            C = zeros(k1-1, Ncells);
            for a = 1:k1
                idx = sub2ind([k1 k2], a, b);
                C(:, idx) = R1(:, a);
            end
            icons(end+1).c = C; %#ok<AGROW>
            icons(end).name   = sprintf('Simple effect of %s at %s=%d (adjacent)', fname{1}, fname{2}, b); %#ok<AGROW>
        end

        % B within each level of A
        for a = 1:k1
            C = zeros(k2-1, Ncells);
            for b = 1:k2
                idx = sub2ind([k1 k2], a, b);
                C(:, idx) = R2(:, b);
            end
            icons(end+1).c = C; %#ok<AGROW>
            icons(end).name   = sprintf('Simple effect of %s at %s=%d (adjacent)', fname{2}, fname{1}, a); %#ok<AGROW>
        end

        % Cell effects: one-hot per cell (there will be k1*k2 of these; 4 if 2x2)
        for a = 1:k1
            for b = 1:k2
                v = zeros(1, Ncells);
                v(sub2ind([k1 k2], a, b)) = 1;
                icons(end+1).c = v; %#ok<AGROW>
                icons(end).name   = sprintf('Cell: %s=%d, %s=%d', fname{1}, a, fname{2}, b); %#ok<AGROW>
            end
        end

    case 3
        k1 = kf(1); k2 = kf(2); k3 = kf(3);
        R1 = pairRows(k1);
        R2 = pairRows(k2);
        R3 = pairRows(k3);

        % A within each (B,C)
        for b = 1:k2
            for c = 1:k3
                C = zeros(k1-1, Ncells);
                for a = 1:k1
                    idx = sub2ind([k1 k2 k3], a, b, c);
                    C(:, idx) = R1(:, a);
                end
                icons(end+1).c = C; %#ok<AGROW>
                icons(end).name   = sprintf('Simple effect of %s at %s=%d, %s=%d (adjacent)', ...
                                         fname{1}, fname{2}, b, fname{3}, c); %#ok<AGROW>
            end
        end

        % B within each (A,C)
        for a = 1:k1
            for c = 1:k3
                C = zeros(k2-1, Ncells);
                for b = 1:k2
                    idx = sub2ind([k1 k2 k3], a, b, c);
                    C(:, idx) = R2(:, b);
                end
                icons(end+1).c = C; %#ok<AGROW>
                icons(end).name  = sprintf('Simple effect of %s at %s=%d, %s=%d (adjacent)', ...
                                         fname{2}, fname{1}, a, fname{3}, c); %#ok<AGROW>
            end
        end

        % C within each (A,B)
        for a = 1:k1
            for b = 1:k2
                C = zeros(k3-1, Ncells);
                for c = 1:k3
                    idx = sub2ind([k1 k2 k3], a, b, c);
                    C(:, idx) = R3(:, c);
                end
                icons(end+1).c = C; %#ok<AGROW>
                icons(end).name  = sprintf('Simple effect of %s at %s=%d, %s=%d (adjacent)', ...
                                         fname{3}, fname{1}, a, fname{2}, b); %#ok<AGROW>
            end
        end

        % Cell effects: one-hot per cell
        for a = 1:k1
            for b = 1:k2
                for c = 1:k3
                    v = zeros(1, Ncells);
                    v(sub2ind([k1 k2 k3], a, b, c)) = 1;
                    icons(end+1).c = v; %#ok<AGROW>
                    icons(end).name  = sprintf('Cell: %s=%d, %s=%d, %s=%d', ...
                                             fname{1}, a, fname{2}, b, fname{3}, c); %#ok<AGROW>
                end
            end
        end
end
end

%--------------------------------------------------------------------------
function R = localPairRows(k)
% (k-1) x k matrix of adjacent differences with entries in {0,1,-1}
R = zeros(k-1, k);
for i = 1:k-1
    R(i,i)   = 1;
    R(i,i+1) = -1;
end
end
