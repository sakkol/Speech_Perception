%% Figure 3: to plot the correlation between accuracy and sentence tracking by the factor of response onset latency
savedir = fullfile(cd, 'Figure_3');
if ~exist(savedir,'dir'),mkdir(savedir),end

%% Plotting accuracy in correlation with the response latency
accr_results = load(fullfile(cd,'PROJECTS_DATA','Speech_Perception','Collected_Results','TrackingTarget_Accuracy','S1_S2_S3_S4_S5_S6_HG_STG_output.mat'));

figure('Units','normalized','Position', [0 0  .3 .5]);
yvals = accr_results.all_entr_accr_corr;
xvals = accr_results.all_bestdelays;
[ccoorr_c,ccoorr_r] = corr(xvals,yvals,'Type','Spearman');

[alleleccols, p, x] = vals2RGB(yvals, 'bwr',[-.3 .3]);
for r = 1:length(xvals)
plot(xvals(r),yvals(r),'.','MarkerSize',40,'Color',alleleccols(r,:))
hold on
end
xlabel('Response-onset (ms)')
ylabel('Entrainment strength (rho)')
set(gca,'FontSize',14,'FontWeight','bold')
plot(xlim,[0 0],'k','LineWidth',3)

print(fullfile(savedir,'Figure_3_corrplot.jpg'),'-djpeg','-r300')

%% plotting the accuracy on STG figure
accr_results = load(fullfile(cd,'PROJECTS_DATA','Speech_Perception','Collected_Results','NoiseInvariance','S1_S2_S3_S4_S5_S6_HG_STG_output.mat'));

sbjs_elecs = accr_results.sbjs_elecs;
all_collapsed_comb = accr_results.all_collapsed_comb;

[~,AllSubElecCoords] = gather_allelecsinfo(sbjs_elecs,'FSAVERAGE');

rm300 = all_collapsed_comb(:,2)<150;
AllSubElecCoords = AllSubElecCoords(rm300,:);
all_collapsed_comb = all_collapsed_comb(rm300,:);
AllSubElecCoords(:,3) = AllSubElecCoords(:,3)+10;
AllSubElecCoords(18:20,2) = AllSubElecCoords(18:20,2)-15;
AllSubElecCoords(1:7,2) = AllSubElecCoords(1:7,2)-7;
AllSubElecCoords(1:7,1) = AllSubElecCoords(1:7,1)+10;
AllSubElecCoords(17,2) = AllSubElecCoords(17,2)+30;

figure
color_STGelecs_wData('rl',all_collapsed_comb(:,2),AllSubElecCoords,'continuous',[],'resp-lat','inferno')
print(fullfile(savedir,'Figure_3_electrodePlot.jpg'),'-djpeg','-r300')

