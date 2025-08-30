%% Figure 2A: plot CAC

% load and select CACs
load(fullfile(cd, 'CAC', 'comb_CAC.mat'),'comb_CAC_all')
load('NeuralData.mat','newData')
ElecLoc=readtable('ElecLoc.xlsx');
area_OI_dtl = {'HG','aSTG','pSTG'};
area_OI = {'HG','STG'};

comb_CAC_sel=[];
for aOI = 1:2
    if aOI == 1
        curr_area_OI = area_OI_dtl;
        selarea = 'Area_dtl';
    else
        curr_area_OI = area_OI;
        selarea = 'Area';
    end
    
    for a = 1:length(curr_area_OI)
        comb_CAC_sel.(curr_area_OI{a})=[];
        comb_CAC_sel.([curr_area_OI{a} '_elec'])={};
        for s = 1:length(newData)
            subj_data = newData{s};
            fprintf('\n\n\t Current subject %s\n\n',subj_data.subj)
            if isfield(subj_data,'trialinfo')
                subj_data = rmfield(subj_data,'trialinfo');
            end
            subj_data = rmfield(subj_data, 'subj');
            % load input
            load(fullfile(cd, 'Analyses_CAC', newData{s}.subj, 'CAC_acrossElecs',[newData{s}.subj, '_wlt_CAC.mat']),'CAC')
            % to select long trials since short ones will be inaccurate
            xx=[];
            for t = 1:length(subj_data.trial)
                xx(t,1) = length(subj_data.time{t});
            end
            
            % where electrodes are:
            elecarea=ElecLoc(strcmp(ElecLoc.Subject,newData{s}.subj),:);
            elecs_OI = elecarea(ismember(elecarea.(selarea),curr_area_OI{a}),:);
            elecs_ind = ismember(subj_data.label(1:end),elecs_OI.Label);
            if sum(elecs_ind)<1,continue,end
            
            comb_CAC_sel.(curr_area_OI{a}) = cat(2,comb_CAC_sel.(curr_area_OI{a}),CAC(xx>6500,elecs_ind,:));
            comb_CAC_sel.([curr_area_OI{a} '_elec'])(end+1,:) = {newData{s}.subj,elecs_OI.Label};
        end
    end
end


%% plot Cerebro-Acoustic Coherence across electrodes
figure('Position', [0 0  1200 1000]);

% HG
for_avg=squeeze(nanmean(comb_CAC_sel.HG(:,:,:),1));
hold on
shadedErrorBar(data_wlt{1}.freq,nanmean(for_avg,1),squeeze(std(for_avg,0,1,'omitnan'))./sqrt(sum(~isnan(for_avg))),'lineprops',{'Color',[0.1569    0.6000    0.1255],'LineWidth',3});
% STG
for_avg=squeeze(nanmean(comb_CAC_sel.STG(:,:,:),1));
hold on
shadedErrorBar(data_wlt{1}.freq,nanmean(for_avg,1),squeeze(std(for_avg,0,1,'omitnan'))./sqrt(sum(~isnan(for_avg))),'lineprops',{'Color',[0.2627    0.3176    0.6902],'LineWidth',3});
xlim([1.5 13])
ylim([-.1 .1])
yticks(-.1:.05:.1)
grid on
ylabel('CAC')
xlabel('Frequency')
legend({'HG','STG'})
plot(xlim,[0 0],'k', 'HandleVisibility','off')

set(gca, 'FontSize',32,'FontWeight','bold');
% sgtitle('How phase aligned the speech envelope and the <20Hz brain activity: Cerebro-acoustic Coherence')

print(fullfile(cd, 'Analyses_CAC','allCAC.png'),'-dpng','-r300')

