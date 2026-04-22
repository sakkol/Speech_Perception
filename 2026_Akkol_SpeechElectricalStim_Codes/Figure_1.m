%% Figure 1 - Example stimulus for task trial design
savedir = fullfile(cd, 'Figure_1');
if ~exist(savedir,'dir'),mkdir(savedir),end

%% Load example data for plot
tmp=load(fullfile(cd,'PROJECTS_DATA','Speech_Perception','S5','iEEG_data','B41','B41_info.mat'));info=tmp.info;
tmp=load(fullfile(cd,'PROJECTS_DATA','Speech_Perception','S5','iEEG_data','B41','B41_ecog.mat'));ecog=tmp.ecog;
data=TDTbin2mat(fullfile(cd,'PROJECTS_DATA','Speech_Perception','S5','raw','B41'));
ecog.TDT_stim_output.trial{1} = data.streams.eS1r.data;
ecog.TDT_stim_output.fs = data.streams.eS1r.fs;
ecog.TDT_stim_output.time{1} = (1:length(ecog.TDT_stim_output.trial{1}))/ecog.TDT_stim_output.fs;

%% plot the example sound stimulus
figure('Units','normalized','Position', [0 0  1 .25]);
trialno = 6;
timeline = (1:length(info.events.Stimuli{trialno}(:,1)))/24000;
stimulus = info.events.Stimuli{trialno}(:,2);
% first plot noisy in the background
plot(timeline,stimulus/max(stimulus),'k')
hold on

% second plot the pre-stim attention sentence
main_stim_loc = fullfile(cd,'Speech_stimuli');
speech_rate = 0.9;
att_file = find_sentence('Pre-stim-Attention-comma',main_stim_loc,speech_rate);
[att_sound, att_fs] = audioread(att_file);
plot(.5 + (1:length(att_sound))/att_fs,att_sound,'r')

% third: plot the target sentence
target_file = find_sentence(info.events.sentence{trialno},main_stim_loc,speech_rate);
[target_sound, target_fs] = audioread(target_file);
plot(.5 + length(att_sound)/att_fs + (1:length(target_sound))/target_fs,target_sound,'c')

% last touches
ylim([-1 1])
yticks([])
% ylabel({'Normalized';'amplitude'})
forxtick=[0 0.5 .5 + length(att_sound)/att_fs .5 + length(att_sound)/att_fs + length(target_sound)/target_fs length(stimulus)/target_fs];
for n = forxtick
    plot([n,n],[-1,1],'k--','LineWidth',2)
end
xtickformat('%,.1f')
xticks(forxtick)
xlim([0 (length(stimulus)/24000)])
% xlim([-.2 .2+(length(stimulus)/24000)])
set(gca,'FontWeight','bold','FontSize',26)
box off

% print
print(fullfile(savedir,'Figure_1_exampleSoundStim.png'),'-dpng','-r300')

%% Plot the electrical stimulation waveform
trl=floor([info.events.trial_onsets(trialno)+0.05 info.events.trial_ends(trialno)+0.05]*ecog.TDT_stim_output.fs);
stim_period = ecog.TDT_stim_output.trial{1}(trl(1):trl(2));
time_stim = (1:length(stim_period))/ecog.TDT_stim_output.fs;

figure('Units','normalized','Position', [0 0  1 .15]);
plot(time_stim,(stim_period/max(stim_period)),'Color',[.5 .5 .5]);
hold on
% last touches
ylim([-1 1])
yticks([])
% ylabel({'Normalized';'amplitude'})

forxtick=[0 0.5 .5 + length(att_sound)/att_fs .5 + length(att_sound)/att_fs + length(target_sound)/target_fs length(stimulus)/target_fs];
for n = forxtick
    plot([n,n],[-1,1],'k--','LineWidth',2)
end
xtickformat('%,.1f')
xticks(forxtick)
xlim([0 time_stim(end)])
% xlim([-.2 .2+(length(stimulus)/24000)])

set(gca,'FontWeight','bold','FontSize',26)
box off

print(fullfile(savedir,'Figure_1_exampleElectricalStim.png'),'-dpng','-r300')

%% plot the electrical stimulation small inline plot
trl=floor([info.events.trial_onsets(trialno)+0.05+5.594 info.events.trial_onsets(trialno)+0.05+5.623]*ecog.TDT_stim_output.fs);
stim_period = ecog.TDT_stim_output.trial{1}(trl(1):trl(2));
time_stim = (1:length(stim_period))/ecog.TDT_stim_output.fs;

figure('Position', [0 0  800 800]);
plot(time_stim,(stim_period/max(stim_period)),'Color',[.3 .3 .3]);

set(gca,'XColor','none','YColor','none')

print(fullfile(savedir,'Figure_1_exampleElectricalStimInline.png'),'-dpng','-r300')

