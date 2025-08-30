%% Analyses: Compute Cerebro-Acoustic Coherence
% Which is the phase difference between speech envelope and neural signal
% in frequency domain compute PLV using fieldtrip

% load neural data in FT and stim info
load('NeuralData.mat','newData')
load('StimulusData.mat')

speech_fs = speechstim(:,2);

% downsample speech envelope to 400Hz same as neural data
amp_env_down=[];comb_CAC_all=[];
for s = 1:length(amp_env)
    % downsample
    amp_env_down{s,1} = resample(amp_env{s},400,speech_fs{s})';
    
    % check the length
    if length(amp_env_down{s,1}) > size(newData{1}.time{s},2)
        amp_env_down{s,1} = amp_env_down{s,1}(1:size(newData{1}.time{s},2));
    elseif length(amp_env_down{s,1}) < size(newData{1}.time{s},2)
        amp_env_down{s,1} = [amp_env_down{s,1},zeros(1,size(newData{1}.time{s},2)-length(amp_env_down{s,1}))];
    end
end
amp_env_down=amp_env_down';

for s = 1:length(newData)
    subj_data = newData{s};
    fprintf('\n\n\t Current subject %s\n\n',subj_data.subj)
    if isfield(subj_data,'trialinfo')
        subj_data = rmfield(subj_data,'trialinfo');
    end
    subj_data = rmfield(subj_data, 'subj');
    
    % add amp_env as a channel and run wavelet
    subj_data.label{end+1} = 'AmpEnv';
    for t=1:length(subj_data.trial)
        subj_data.trial{t} = cat(1,subj_data.trial{t},amp_env_down{t});
    end
    data_wlt=[];CAC=zeros(length(subj_data.trial),length(subj_data.label)-1,67);
    for t = 1:length(subj_data.trial)
        if strcmp(newData{s},'NS127_2') && t==17,continue,end % trial 17 has a huge artefact in this patient, needs to be skipped
        fprintf('\n\n\t Running for trial #%d\n\n',t)
        % run wavelet
        cfg       = [];
        cfg.trials= t;
        cfg.keeptrials = 'yes';
        curr_data      = ft_timelockanalysis(cfg, subj_data);
        cfg                   = [];
        cfg.method            = 'wavelet';
        freq                  = [1 200];
        nf                    = length(freq(1):3:freq(2));
        cfg.foi               = logspace(log10(freq(1)),log10(freq(2)),nf);
        nb_cycles = zeros(size(cfg.foi));
        nb_cycles(cfg.foi<2)                = 4;
        nb_cycles(cfg.foi<4 & cfg.foi>=2)   = 4;
        nb_cycles(cfg.foi<9 & cfg.foi>=4)   = 5;
        nb_cycles(cfg.foi<13 & cfg.foi>=9)  = 6;
        nb_cycles(nb_cycles==0)             = 7;
        cfg.width             = nb_cycles;
        cfg.pad               = ceil(max(cellfun(@numel, subj_data.time)/subj_data.fsample));
        cfg.toi               = curr_data.time(1):0.01:curr_data.time(end);
        cfg.keeptrials        = 'yes';
        cfg.keeptaper         = 'yes';
        cfg.output            = 'fourier';
        data_wlt{t}           = ft_freqanalysis(cfg,curr_data);
        
        data_wlt{t}.dimord = 'rpt_chan_freq_time';
        cfg           = [];
        cfg.method    = 'plv';
        cfg.channelcmb= data_wlt{t}.label(1:end-1);
        cfg.channelcmb(:,2) = data_wlt{t}.label(end);
        cfg.complex   = 'angle';
        coh_bazal     = ft_connectivityanalysis(cfg, data_wlt{t});
        
        CAC(t,:,:) = nanmean(coh_bazal.plvspctrm,3);
    end
    
    save_folder = fullfile(cd, 'Analyses_CAC',newData{s}.subj, 'CAC_acrossElecs');
    if ~exist(save_folder,'dir'),mkdir(save_folder),end
    save(fullfile(save_folder,[newData{s}.subj, '_wlt_CAC.mat']),'data_wlt','CAC','-v7.3')
    
    comb_CAC_all = cat(2,comb_CAC_all,CAC);
end
save(fullfile(cd, 'Analyses_CAC', 'comb_CAC.mat'),'comb_CAC_all')
