%% Figure 2B: plotting ERP of HG and STG to only first peakRate and peakEnv events
% peakRate (pR) = acoustic edge
% peakEnvelope (pE) = acoustic peak

save_folder = fullfile(cd, 'Figure_2B_ERP');
if ~exist(save_folder,'dir'),mkdir(save_folder),end
ElecLoc=readtable('ElecLoc.xlsx');
load('NeuralData.mat')
plw=2;
HG_col = [0.1569,0.6000,0.1255];
STG_col = [0.2627,0.3176,0.6902];
area_OI_dtl = {'HG','aSTG','pSTG'};
area_OI = {'HG','STG'};

% first arrange the pR and pR events
load('StimulusData.mat','peakRate','peakEnv')
% loop events (pR or pE) to find the ones that are first
pR_trials=cell(length(peakRate),1);pR_times=cell(length(peakRate),1);
pE_trials=cell(length(peakRate),1);pE_times=cell(length(peakRate),1);
for t=1:length(peakRate) % loop the stimuli:
    for e = 1:length(peakRate{t})
        if e==1
            pR_trials{t}(end+1,1) = 1;
            pR_times{t}(end+1,1) = peakRate{t}(e);
        end
    end
    for e = 1:length(peakEnv{t})
        if e==1
            pE_trials{t}(end+1,1) = 1;
            pE_times{t}(end+1,1) = peakEnv{t}(e)-0.0001;
        end
    end
end
xxx=[pR_times{:}]';

%% plotting
for aOI = 2%1:2
    if aOI == 1
        curr_area_OI = area_OI_dtl;
        selarea = 'Area_dtl';
        figure('Units','normalized','Position', [0 0  .6 1]);
    else
        curr_area_OI = area_OI;
        selarea = 'Area';
        figure('Units','normalized','Position', [0 0  .3 .35]);
    end
    plh=length(curr_area_OI);

    for a = 1:length(curr_area_OI)

        comb_itpc=[];
        comb_erp_pR=[];comb_hfa_pR=[];
        comb_erp_pE=[];comb_hfa_pE=[];

        for s=1:length(newData)
            subj_data = newData{s};

            % use SP_epoch_multi to get ERP
            pR_erp=[];pR_hfa=[];pE_erp=[];pE_hfa=[];subj_data = rmfield(subj_data,'subj');
            for t=1:54
                if ~ismember(t,find(xxx>0.14)),continue,end
                cfg       = [];
                cfg.trials= t;
                cfg.keeptrials = 'yes';
                cfg.preproc.detrend = 'yes';
                cfg.preproc.demean = 'yes';
                cfg.preproc.baselinewindow = [0 0.1];
                curr_data      = ft_timelockanalysis(cfg, subj_data);curr_data.fsample = subj_data.fsample;
                if ismember(s,7:12)
                    curr_data.trial = curr_data.trial/1000000;
                end
                [tmp,~,time_erp] = SP_epoch_multi(curr_data,pR_trials{t},pR_times{t},-0.12,0.34);pR_erp=cat(1,pR_erp,tmp(:,:,1:185));
                [tmp,~,~] = SP_epoch_multi(curr_data,pE_trials{t},pE_times{t},-0.12,0.34);pE_erp=cat(1,pE_erp,tmp(:,:,1:185));
            end

            % select electrodes that have significant Rayleigh
            curr_data.subj=newData{s}.subj;

            % where electrodes are:
            elecarea=ElecLoc(strcmp(ElecLoc.Subject,newData{s}.subj),:);
            elecs_OI = elecarea(ismember(elecarea.(selarea),curr_area_OI{a}),:);
            elecs_ind = ismember(curr_data.label,elecs_OI.Label);
            if sum(elecs_ind) < 1, continue,end

            comb_erp_pR = cat(1,comb_erp_pR,nanmean(pR_erp(:,elecs_ind,:),2));
            comb_erp_pE = cat(1,comb_erp_pE,nanmean(pE_erp(:,elecs_ind,:),2));
        end

        ftrip = [];
        ftrip.time=time_erp;
        ftrip.trial=comb_erp_pE;
        [smoothed_ftrip] = master_smoothData(ftrip,0.02);
        comb_erp_pE=smoothed_ftrip.trial;

        ftrip.trial=comb_erp_pR;
        [smoothed_ftrip] = master_smoothData(ftrip,0.02);
        comb_erp_pR=smoothed_ftrip.trial;

        % plot ERP of pR
        subplot(plh, plw, 1)
        %         title('ERP')
        if a==1
            shadedErrorBar(time_erp,squeeze(mean(comb_erp_pR,1)),squeeze(stderr(comb_erp_pR,1)),'lineprops',{'Color',HG_col,'LineWidth',2})
        else
            shadedErrorBar(time_erp,squeeze(mean(comb_erp_pR,1)),squeeze(stderr(comb_erp_pR,1)),'lineprops',{'Color',STG_col,'LineWidth',2})
            %             legend({'HG','STG'})
            hold on
            xlim([-.2 .3])
            xticks(-.2:.1:.3)
            ylims=ylim;
            plot([0 0],ylims,'k','HandleVisibility','off')
            plot(xlim,[0 0],'Color',[0.6510    0.6510    0.6510],'HandleVisibility','off')
            ylabel('Voltage (V)');
            ylim(ylims)
            box off
            set(gca, 'FontSize',13,'FontWeight','bold');
        end

        % plot ERP of pE
        subplot(plh, plw, 2)
        title('ERP')
        if a==1
            shadedErrorBar(time_erp,squeeze(mean(comb_erp_pE,1)),squeeze(stderr(comb_erp_pE,1)),'lineprops',{'Color',HG_col,'LineWidth',2})
        else
            shadedErrorBar(time_erp,squeeze(mean(comb_erp_pE,1)),squeeze(stderr(comb_erp_pE,1)),'lineprops',{'Color',STG_col,'LineWidth',2})
            %             legend({'HG','STG'})
            hold on
            xlim([-.2 .3])
            xticks(-.2:.1:.3)
            ylims=ylim;
            plot([0 0],ylims,'k','HandleVisibility','off')
            ylabel('Voltage (V)');
            plot(xlim,[0 0],'k','HandleVisibility','off')
            ylim(ylims)
            box off
            set(gca, 'FontSize',13,'FontWeight','bold');
        end

    end
    % main title
    %     sgtitle({['ITPC comparison for ' num2str(length(newData)) ' subjects'];''}, 'FontSize',16,'FontWeight','bold')

    % Save the figure
    print(fullfile(save_folder,[strjoin(curr_area_OI,'-'), '_ERP.jpg']),'-djpeg','-r300')

end
