% Figure 1B: plot the density of acoustic edge and acoustic peak events
load('StimulusData.mat','peakRate','peakEnv')
save_folder = fullfile(cd, 'Figure_1B');
if ~exist(save_folder,'dir'),mkdir(save_folder),end
peakEnv_col=[0.3647,0.4196,0.7882];
peakRate_col = [0.9216,0.4235,0.4235];

dfs_peakRate=[];
for t = 1:length(peakRate)
    dfs_peakRate = [dfs_peakRate;1./diff(peakRate{t})];
end
dfs_peakEnv=[];
for t = 1:length(peakRate)
    dfs_peakEnv = [dfs_peakEnv;1./diff(peakEnv{t})];
end

% plotting the histogram of intervals
figure('Units','normalized','Position', [0 0  .4 .5]);
steps_int=0.2;
histogram(dfs_peakRate,steps_int:steps_int:20,'FaceColor',peakRate_col,'FaceAlpha',0.2)
hold on
histogram(dfs_peakEnv,steps_int:steps_int:20,'FaceColor',peakEnv_col,'FaceAlpha',0.2)
[counts,centers] = hist(dfs_peakRate,steps_int:steps_int:20);
plot(centers,smooth(counts,3),'Color',peakRate_col,'LineWidth',2)
hold on
[counts,centers] = hist(dfs_peakEnv,steps_int:steps_int:20);
plot(centers,smooth(counts,3),'Color',peakEnv_col,'LineWidth',2)
xlim([0 13])
ylim([0 210])
yticks(0:40:200)
ylabel('Density (count)')
xlabel('Frequency (Hz)')
box off
set(gca, 'FontSize',24,'FontWeight','bold');
title('Density of how often events occur')
print(fullfile(save_folder,'Figure1B_acousticEvents.png'),'-dpng','-r300')
