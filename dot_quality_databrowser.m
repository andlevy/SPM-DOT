function dot_quality_databrowser(S)


data.label          = Y.chlabel;
data.time           = {Y.time};
data.trial          = {Y.y'};
data                = ft_datatype_raw(data);

cfg                 = [];
cfg.preproc.demean  = 'yes';
cfg.viewmode        = 'vertical';
cfg.continuous      = 'no';
cfg.ylim            = 'maxabs';
cfg.channel         = 'CH1(*';Y.chlabel; % only show channels starting with Rx
cfg                 = ft_databrowser(cfg,data);