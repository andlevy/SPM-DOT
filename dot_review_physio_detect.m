function dot_review_physio_detect(S)

S                 = [];
S.D               = D;
S.modality        = 'phys';
S.cardiac_type    = 'ecg';
S.metric{1}.process    = 'heartrate';
S.metric{1}.ctimes     = fullfile(SDirs{iS},'2_PREPROC','ctimes.mat');


for m = 1:numel(S.metric)
    load(S.metric{1}.ctimes)
end


itimes  = [];
times   = ctimes.time;
rtimes  = ctimes.rtimes
for r = 1:length(rtimes)
    [~,i]     =  min(abs(times - rtimes(r)));
    itimes(r) = i;
end

rr     = 1./diff(rtimes) *60;
rrtime = rtimes(2:end);

%-------------------
S.data{1}.modality      = 'phys';
S.data{1}.chtype        = 'cardio';
S.data{1}.chlabel       = 'HP';


D           = dot_load(S);
[Y,folds]   = dot_struct_unflat(D.Y,fieldnames(S.data{1}));

figure
subplot(3,1,1)
hold on
h1 = plot(Y(1).time,Y(1).y);
plot(rtimes,Y(1).y(itimes),'o')
axis tight
title('Detected events')

subplot(3,1,2)
hold on
ul = repmat(mean(rr) + std(rr)*3,1,length(rr));
ll = repmat(mean(rr) - std(rr)*3,1,length(rr));
h2 = plot(rrtime,rr);
plot(Y(3).time,Y(3).y)
plot(Y(4).time,Y(4).y)
plot(rrtime,ul,'--','LineWidth',2)
plot(rrtime,ll,'--','LineWidth',2)
axis tight
title('Heart Rate')

subplot(3,1,3)
hold on
h3 = plot(Y(5).time,Y(5).y);

plot(rtimes,Y(5).y(itimes),'o')
axis tight
title('Heart Phase')

linkaxes([h1.Parent, h2.Parent, h3.Parent], 'x');


figure
hold on
plot(R(:,3:6))

