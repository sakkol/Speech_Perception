% Figure_1A: example sound stimulus from Hank the Cow dog story
[speech,Fs] = audioread('example_stim.wav');
itwas(1) = 52.54;
itwas(2) = 56.2;
speech = speech(floor(itwas(1)*Fs):floor(itwas(2)*Fs));
[peakRate, peakEnv, amp_env, deriv_amp_env] = get_speech_peaks(speech,Fs,0);
load(fullfile('example_stim_info.mat'),'sentence','word_info','phoneme_info','speech','Fs')

figure('Units','normalized','Position', [0 0  1 .35]);
hold on
p1=plot((1:length(speech))/Fs,speech,'Color',[0.651,0.651,0.651]);
y=[-1 1];
peakEnv_col=[0.3647,0.4196,0.7882];
amp_env = amp_env*(1/max(amp_env));
p2=plot((1:length(amp_env))/Fs,amp_env,'Color',peakEnv_col,'LineWidth',2);
% plot([peakEnv/Fs peakEnv/Fs],[y(1) y(2)],'r','LineWidth',1,'LineStyle','--');
for p=1:length(peakEnv)
    ha = annotation('arrow');  % store the arrow information in ha
    ha.Parent = gca;           % associate the arrow the the current axes
    ha.X = [peakEnv(p)/Fs peakEnv(p)/Fs];          % the location in data units
    ha.Y = [amp_env(peakEnv(p))+0.2 amp_env(peakEnv(p))];
    ha.LineWidth  = 3;          % make the arrow bolder for the picture
    ha.HeadWidth  = 15;
    ha.HeadLength = 15;
    ha.Color=peakEnv_col;
end

peakRate_col = [0.9216,0.4235,0.4235];
deriv_amp_env = deriv_amp_env*(1/max(abs(deriv_amp_env)));
p4=plot((1:length(deriv_amp_env))/Fs,deriv_amp_env,'Color',peakRate_col,'LineWidth',2);
for p=1:length(peakRate)
    ha = annotation('arrow');  % store the arrow information in ha
    ha.Parent = gca;           % associate the arrow the the current axes
    ha.X = [peakRate(p)/Fs peakRate(p)/Fs];          % the location in data units
    ha.Y = [deriv_amp_env(peakRate(p))+0.2 deriv_amp_env(peakRate(p))];
    ha.LineWidth  = 3;          % make the arrow bolder for the picture
    ha.HeadWidth  = 15;
    ha.HeadLength = 15;
    ha.Color=peakRate_col;
end

xlim([0 -0.1+length(deriv_amp_env)/Fs])
ylim(y)
xlabel('Time (s)')
ylabel('Normalized amplitude')
set(gca, 'FontSize',22,'FontWeight','bold','XGrid','off','FontName','Arial','TickLength',[0 0]);

ylim([-.8 1.5])
set(gca,'xtick',[])
h = gca;
h.XAxis.Visible = 'off';
yticks([])

onsoff = [word_info.onset];
onsoff(7)=[];onsoff(end)=onsoff(end)+0.03;onsoff(2)=onsoff(2)+0.03;
z1=plot([onsoff onsoff],ylim,'k','LineWidth',2,'LineStyle','--');

splsent = word_info.word;splsent(7)=[];
for s = 1:length(splsent)
    text(onsoff(s)+.006,1.4,lower(splsent{s}),'FontSize',24,'Color','k')
end

% 200ms scale
plot([onsoff(6)+0.005 onsoff(6)+0.205],[-.5 -.5],'Color','k','LineWidth',2)
text(onsoff(6)+0.105,-0.6,'200 ms','HorizontalAlignment','center','FontSize',20,'FontWeight','bold','FontName','Arial')

save_folder = fullfile(cd, 'Figure_1A');
if ~exist(save_folder,'dir'),mkdir(save_folder),end
print(fullfile(save_folder,'exampleStim.png'),'-dpng','-r300')
