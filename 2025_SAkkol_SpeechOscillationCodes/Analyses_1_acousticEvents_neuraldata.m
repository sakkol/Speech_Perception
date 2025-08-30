%% Analysis to choose acoustic events, gather acoustic event locked neural 
%% data and calculating ITPC across all frequencies
% peakRate (pR) = acoustic edge
% peakEnvelope (pE) = acoustic peak

% load neural data in FT and stim info
load('NeuralData.mat','newData')
load(fullfile('StimulusData.mat'),'peakRate','peakEnv')
res_dir = cd;

%% Calculate ERP-HFA-ITPCz locked to peakRate and peakEnv events 0.8 sec apart
% first arrange the pR and pR events
% loop events (pR or pE) to find the ones that are "800ms" apart
pR_trials=cell(length(peakRate),1);pR_times=cell(length(peakRate),1);
pE_trials=cell(length(peakRate),1);pE_times=cell(length(peakRate),1);
for t=1:length(peakRate) % loop the stimuli:
    for e = 2:length(peakRate{t})-1 % skip the first event
        if peakRate{t}(e) + 0.8 > newData{1}.time{t}(end)
            continue
        elseif peakRate{t}(e) - 0.8 < 0
            continue
        elseif peakRate{t}(e+1) - peakRate{t}(e) >= 0.8
            pR_trials{t}(end+1,1) = 1;
            pR_times{t}(end+1,1) = peakRate{t}(e);
        end
    end
    for e = 2:length(peakEnv{t})-1 % skip the first event
        if peakEnv{t}(e) + 0.8 > newData{1}.time{t}(end)
            continue
        elseif peakEnv{t}(e) - 0.8 < 0
            continue
        elseif peakEnv{t}(e+1) - peakEnv{t}(e) >= 0.8
            pE_trials{t}(end+1,1) = 1;
            pE_times{t}(end+1,1) = peakEnv{t}(e)-0.0001;
        end
    end
end

% loop subjects to separate the ERP-HFA-ITPCz locked to events
for s = 1:length(newData)
    subj_data = newData{s};
    fprintf('\n\n\t Current subject %s\n\n',subj_data.subj)
    if isfield(subj_data,'trialinfo')
        subj_data = rmfield(subj_data,'trialinfo');
    end
    subj_data = rmfield(subj_data, 'subj');
    pR_erp=[];pE_erp=[];pR_tf=[];pE_tf=[];pR_hfa=[];pE_hfa=[];
    for t = 1:length(peakRate) % loop the stimuli:
        if strcmp(newData{s}.subj,'NS127_2') && (t==11 || t==36),continue,end % trials 11 and 36 have a huge artefact in this patient, needs to be skipped
        if isempty(pE_trials{t}),continue,end % skip the stim that lacks any peakEnv events
        if isempty(pR_trials{t}),continue,end % skip the stim that lacks any peakRate events
        
        fprintf('\n\n\t Running for trial #%d\n\n',t)
        % run wavelet
        cfg       = [];
        cfg.trials= t;
        cfg.keeptrials = 'yes';
        curr_data      = ft_timelockanalysis(cfg, subj_data);curr_data.fsample = subj_data.fsample;
        cfg                   = [];
        cfg.method            = 'wavelet';
        freq                  = [1 200];
        nf                    = length(freq(1):3:freq(2));
        cfg.foi               = logspace(log10(freq(1)),log10(freq(2)),nf);
        nb_cycles = zeros(size(cfg.foi));
        nb_cycles(cfg.foi<2)                = 3;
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
        data_wlt              = ft_freqanalysis(cfg,curr_data);
        
        % from fourierspectrum to powerspectrum for HFA
        cfg                = [];
        cfg.output         = 'abs';
        cfg.keeptrials     = 'no';
        cfg.frequency      = [70 150];
        hfa_wlt            = ft_freqdescriptives(cfg,data_wlt);
        
        % Baseline correct time-freq data for HFA
        baseline = [hfa_wlt.time(1) hfa_wlt.time(end)];
        cfg              = [];
        cfg.baseline     =  baseline; % seconds
        cfg.baselinetype = 'relative';
        cfg.parameter    = 'powspctrm';
        [hfa_wlt]    = ft_freqbaseline(cfg, hfa_wlt);
        cfg                = [];
        cfg.frequency      = [70 150];
        cfg.avgoverfreq    = 'yes';
        hfa_wlt            = ft_selectdata(cfg, hfa_wlt);
        data_wlt.dimord='rpt_chan_freq_time';
        
        % use SP_epoch_multi to get both ERP, TF and HFA
        [tmp,~,time_erp] = SP_epoch_multi(curr_data,pR_trials{t},pR_times{t},-0.5,0.8);pR_erp=cat(1,pR_erp,tmp);
        [tmp,~,~] = SP_epoch_multi(curr_data,pE_trials{t},pE_times{t},-0.5,0.8);pE_erp=cat(1,pE_erp,tmp);
        
        [tmp,freq_wlt,time_wlt] = SP_epoch_multi(data_wlt,pR_trials{t},pR_times{t},-0.5,0.8);pR_tf=cat(1,pR_tf,tmp);
        [tmp,~,~] = SP_epoch_multi(data_wlt,pE_trials{t},pE_times{t},-0.5,0.8);pE_tf=cat(1,pE_tf,tmp);
        
        [tmp,~,~] = SP_epoch_multi(hfa_wlt,pR_trials{t},pR_times{t},-0.5,0.8);pR_hfa=cat(1,pR_hfa,tmp);
        [tmp,~,~] = SP_epoch_multi(hfa_wlt,pE_trials{t},pE_times{t},-0.5,0.8);pE_hfa=cat(1,pE_hfa,tmp);
        
    end
    
    % Calculate ITPC and ITPCz
    itpcz = [];itpc = [];
    % for peakRate
    tmp      = pR_tf./abs(pR_tf);   % divide by amplitude
    tmp      = sum(tmp,1,'omitnan');                            % sum angles across trials
    tmp      = abs(tmp)/size(pR_tf,1);       % take the absolute value and normalize
    itpc(1,:,:,:) = squeeze(tmp); % remove the first singleton dimension
    itpcz(1,:,:,:) = size(pR_tf,1) * squeeze(tmp).^2; % remove the first singleton dimension and n*ITPC^2
    % for peakEnv
    tmp      = pE_tf./abs(pE_tf);   % divide by amplitude
    tmp      = sum(tmp,1,'omitnan');                            % sum angles across trials
    tmp      = abs(tmp)/size(pE_tf,1);       % take the absolute value and normalize
    itpc(2,:,:,:) = squeeze(tmp); % remove the first singleton dimension
    itpcz(2,:,:,:) = size(pE_tf,1) * squeeze(tmp).^2; % remove the first singleton dimension and n*ITPC^2
    
    % save calculated output for next time
    save_folder = fullfile(res_dir,newData{s}.subj,'acousticEvents_neuraldata');
    if ~exist(save_folder,'dir'),mkdir(save_folder),end
    save(fullfile(save_folder,[newData{s}.subj, '_acousticEvents_neuraldata.mat']),'pR_erp','pE_erp','pR_tf','pE_tf','pR_hfa','pE_hfa','itpcz','itpc','time_erp','time_wlt','freq_wlt')
    
end

