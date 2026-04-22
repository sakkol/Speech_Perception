%% Figure 2: plotting accuracy across 3 conditions for 6 subjects
data_root = cd;
project_name = 'Speech_Perception';

AllBlockInfo = readtable(fullfile(data_root,'PROJECTS_DATA',project_name,[project_name '_BlockInfo.xlsx']));
subjects = unique(AllBlockInfo.sbj_ID);

%% loop the subjects to get the accuracy for each condition
% pre-allocate
cond_corrects={};cond_corrects_tables={};
cond_nonzeros={};cond_nonzeros_tables={};
plot_col=[];StimSide=[];StimMethod=[];Lang=[];
SNRs=[];

for s = 1:length(subjects)
    
    sbj_ID = subjects{s};
    Sbj_Metadata = makeSbj_Metadata(data_root, project_name, sbj_ID); % 'SAkkol_Stanford'
    
    % Get params directly from BlockList excel sheet
    curr_block = AllBlockInfo.BlockList(strcmp(AllBlockInfo.sbj_ID,sbj_ID) & AllBlockInfo.TargAccr_Testing==1);
    if isempty(curr_block)
        subjects{s}='';
        continue
    else
        curr_block = curr_block{1};
        if strcmp(AllBlockInfo.StimLoc(strcmp(AllBlockInfo.sbj_ID,sbj_ID) & AllBlockInfo.TargAccr_Testing==1 ...
                & AllBlockInfo.preproc_FU==1), 'bolt')
            plot_col(s,:) = [1.000000000000000   0.411764705882353   0.160784313725490];
        elseif strcmp(AllBlockInfo.StimLoc(strcmp(AllBlockInfo.sbj_ID,sbj_ID) & AllBlockInfo.TargAccr_Testing==1 ...
                & AllBlockInfo.preproc_FU==1), 'epicranial')
            plot_col(s,:) = [0.466666666666667   0.674509803921569   0.188235294117647];
        end
    end
    StimSide{end+1,1} = upper(AllBlockInfo.StimSide{strcmp(AllBlockInfo.sbj_ID,sbj_ID) & strcmp(AllBlockInfo.BlockList,curr_block)});
    StimMethod{end+1,1} = lower(AllBlockInfo.StimLoc{strcmp(AllBlockInfo.sbj_ID,sbj_ID) & strcmp(AllBlockInfo.BlockList,curr_block)});
    Lang{end+1,1} = lower(AllBlockInfo.Language{strcmp(AllBlockInfo.sbj_ID,sbj_ID) & strcmp(AllBlockInfo.BlockList,curr_block)});
    
    % Load response table
    response_table = readtable(fullfile(Sbj_Metadata.behavioral_root, curr_block, [curr_block '_response_table.xlsx']));
    
    % convert code column into double
    coll=[];
    if iscell(response_table.Condition_Code)
        for i=1:size(response_table,1)
            coll(i,1) = str2double(cell2mat(response_table.Condition_Code(i)));
        end
        response_table.Condition_Code = coll;
    end
    
    % convert sub/verb/numb/adj/noun column into string if needed
    for c=4:8
        if isnumeric(response_table.(response_table.Properties.VariableNames{c}))
            response_table.(response_table.Properties.VariableNames{c}) = cellstr(num2str(response_table.(response_table.Properties.VariableNames{c})));
        end
    end
    
    % Read conditions:
    all_cond_codes = sort(unique(response_table.Condition_Code));
    all_cond_names=cell(1,length(all_cond_codes));
    for c=1:length(all_cond_codes)
        all_cond_names{c} = response_table.Condition_Name{response_table.Condition_Code==all_cond_codes(c)};
    end
    
    % collect correct response table for each condition
    for c=1:length(all_cond_codes)
        cond_corrects_tables{s,c} = str2double(response_table{response_table.Condition_Code==all_cond_codes(c),4:8}) == 1;
        cond_corrects{s,c} = sum(sum(cond_corrects_tables{s,c}));
        cond_nonzeros_tables{s,c} = str2double(response_table{response_table.Condition_Code==all_cond_codes(c),4:8}) ~= 0;
        cond_nonzeros{s,c} = sum(sum(cond_nonzeros_tables{s,c}));
        %     subj_corr{c} = sum(ismember(response_table{response_table.Condition_Code==all_cond_codes(c),4},'1'));
        %     verb_corr{c} = sum(ismember(response_table{response_table.Condition_Code==all_cond_codes(c),5},'1'));
        %     num_corr{c} = sum(ismember(response_table{response_table.Condition_Code==all_cond_codes(c),6},'1'));
        %     adj_corr{c} = sum(ismember(response_table{response_table.Condition_Code==all_cond_codes(c),7},'1'));
        %     noun_corr{c} = sum(ismember(response_table{response_table.Condition_Code==all_cond_codes(c),8},'1'));
    end
    
    % lastly get the SNR
    load(fullfile(Sbj_Metadata.iEEG_data,curr_block,[curr_block '_info.mat']),'info')
    SNRs(end+1,1) = info.events.trial_details{1}.SNR;
    
end

cond_corrects = cell2mat(cond_corrects);
cond_nonzeros = cell2mat(cond_nonzeros);
subjects = subjects(~cellfun(@isempty,subjects));
plot_col(plot_col(:,1)==0,:) = [];

%% plot the accuracy as raw numnbers along with MEAN of all
figure('Position',[0 0 800 1000])
for b = 1:size(cond_corrects,1)
    plot(1:3,cond_corrects(b,:),'-s','Color',plot_col(b,:),'LineWidth',4,'MarkerFaceColor',plot_col(b,:),'MarkerSize',14)
%     text(3.05,cond_corrects(b,3),['Participant ' num2str(b)],'FontSize',20,'Color',plot_col(b,:),'FontWeight','bold')
    hold on
end
plot(1:3,mean(cond_corrects,1),'-^','Color','k','LineWidth',4,'MarkerFaceColor','k','MarkerSize',18)

xlim([.5 3.5])
ylim([30 90])
yticks(30:10:90)
set(gca,'FontSize',24,'FontWeight','bold')
set(gca,'XTick',1:3,'xticklabels',{'','',''})
% set(gca,'xticklabels',{'No-stimulation','50ms\\Delay','200ms\\newlineDelay'})
grid on
box off

%% save
savedir = fullfile(cd, 'Figure_2');
if ~exist(savedir,'dir'),mkdir(savedir),end
print(fullfile(savedir,'Figure_2_beh_results.png'),'-dpng','-r300')

