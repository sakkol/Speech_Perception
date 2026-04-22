%% entrainment - accuracy correlation for target sentence
% Idea: looking at the electrodes that are correlate with the speech
% envelope during target sentence perception
AllBlockInfo = readtable('Speech_Perception_BlockInfo.xlsx');
sbj_block = AllBlockInfo(AllBlockInfo.TargAccr_Testing==1,1:2);
sbj_block = table2cell(sbj_block);

for s=1:size(sbj_block,1)
    SP_noiseInvariance(sbj_block(s,:),{'HG','STG'},cd) % function is part of Speech_Perception repository
end

for s=1:size(sbj_block,1)
    SP_TrackingTarget_Accuracy(sbj_block(s,:),{'HG','STG'},cd,fullfile(cd,'Speech_stimuli')) % function is part of Speech_Perception repository
end
