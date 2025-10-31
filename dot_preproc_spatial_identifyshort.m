function D = dot_preproc_spatial_identifyshort(S)


% Load data
%--------------------------------------------------------------------------
D         = dot_load(S);
[Y,lab]   = dot_struct_unflat(D.Y,'modality');
idx       = find(strcmpi(lab,'nirs'));

% Get sensor-detector configuration
%--------------------------------------------------------------------------
R       = D.modalityinfo.nirs.R;
xyz_s   = R.s.xyzS;
xyz_d   = R.d.xyzS;
is      = R.ch_sd(:,2);
id      = R.ch_sd(:,3);
s       = xyz_s(:,is);
d       = xyz_d(:,id);
chnum   = Y(idx).chnum;
chdist  = Y(idx).chdist;

switch lower(S.method)
    case 'distance'
        % Euclidian distance
        %------------------------------------------------------------------
        m  = sqrt(sum((s - d).^2, 1));

        % Identify channels with distances less than threshold
        %------------------------------------------------------------------
        i_short = m <= S.distance;

    case 'manual'
        i_short = ismember(unique(chnum),S.chnum);

end

i               = ismember(chnum,find(i_short));
j               = ismember(chnum,find(~i_short));
chdist(i)       = repmat({'short'},1,sum(i));
chdist(j)       = repmat({'long'},1,sum(j));
Y(idx).chdist   = chdist;

D.Y             = dot_struct_flat(Y);
D               = dot_save(D,S,'s');

plot3fn = @(X) plot3(X(1,:),X(2,:),X(3,:),'.','MarkerSize',20);
figure
hold on
ps  = plot3fn(s);
pd1 = plot3fn(d(:,~i_short));
pd2 = plot3fn(d(:,i_short));
axis equal



