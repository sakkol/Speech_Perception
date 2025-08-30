%% Figure 3: Plot ITPC in theta band in 2D and averaged

% load neural data in FT and stim info
load('NeuralData.mat')
ElecLoc=readtable('ElecLoc.xlsx');

% set some basics
save_folder = fullfile(cd,'Figure_3');
if ~exist(save_folder,'dir'),mkdir(save_folder),end
fc = master_ColorMaps('roma',4);
area_OI_dtl = {'HG','aSTG','pSTG'};
area_OI = {'HG','STG'};
plw=2;

for aOI = 1:2
    if aOI == 1
        curr_area_OI = area_OI_dtl;
        selarea = 'Area_dtl';
        figure('Units','normalized','Position', [0 0  .5 1]);
    else
        curr_area_OI = area_OI;
        selarea = 'Area';
        figure('Units','normalized','Position', [0 0  .5 .6]);
    end
    plh=length(curr_area_OI);

    for a = 1:length(curr_area_OI)
                
        comb_itpc=[];
        itpc_gr=[];
        
        for s=1:length(newData)
            curr_data = newData{s};
            
            % load individually separated neural data
            load(fullfile(res_dir,curr_data.subj,'acousticEvents_neuraldata',[curr_data.subj, '_acousticEvents_neuraldata.mat']),'pE_hfa','itpc','time_wlt','freq_wlt','pR_tf');
            
            % where electrodes are:
            elecarea=ElecLoc(strcmp(ElecLoc.Subject,newData{s}.subj),:);
            elecs_OI = elecarea(ismember(elecarea.(selarea),curr_area_OI{a}),:);
            elecs_ind = ismember(curr_data.label,elecs_OI.Label);
            if sum(elecs_ind) < 1, continue,end
            
            % prepare cycles and theta frequency
            cycle_OI = [[-1 0];[0 1];[1 2];[2 3]];dim2name = {'-1cyc','+1cyc','+2cyc','+3cyc'};
            freq_OI = freq_wlt(freq_wlt>4 & freq_wlt < 9);
            
            % select electrodes that have significant Rayleigh
            % run Rayleigh statistics if each electrode shows a difference
            dim=size(pR_tf);% fourierspctrm is 'rpttap_chan_freq_time'
            out=[];
            out.ps=zeros(dim(2:4)); %ch x frq x t
            for r=1:dim(3) %loop freq
                for rr=1:dim(2) %loop channels
                    [out.ps(rr,r,:), ~] = rayleigh(squeeze(angle(pR_tf(:,rr,r,:))));
                end
            end
            clear rrr rr r dim
            
            elecss = find(elecs_ind);
            for e = 1:length(elecss)
                comb_angles=cell([2,1]);
                for f = 1:length(freq_OI)
                    for c = 1:2
                        tmp=cycle_OI(c,:)./freq_OI(f);
                        time_OI = tmp(1)<time_wlt & time_wlt<tmp(2);
                        comb_angles{c,1} = vertcat(comb_angles{c,1},squeeze(out.ps(elecss(e),freq_wlt==freq_OI(f),time_OI)));
                    end
                end
                
                if sum(comb_angles{1, 1}<0.01) < 0.05* length(comb_angles{1, 1})
                    elecs_ind(elecss(e)) = 0;
                end
            end
            if sum(elecs_ind) < 1, continue,end
            
            comb_itpc = cat(2,comb_itpc,itpc(1,elecs_ind,freq_wlt>.8 & freq_wlt<19,:));
            
            
            if isempty(itpc_gr),itpc_gr=cell(length(freq_OI),length(cycle_OI));end
            for f = 1:length(freq_OI)
                for c = 1:length(cycle_OI)
                    tmp=cycle_OI(c,:)./freq_OI(f);
                    time_OI = tmp(1)<time_wlt & time_wlt<tmp(2);
                    
                    itpc_gr{f,c}=horzcat(itpc_gr{f,c},squeeze(nanmean(itpc(1,elecs_ind,freq_wlt==freq_OI(f),time_OI),4)));
                end
                dim1name{f} = [ num2str(freq_OI(f)) 'Hz'];
            end
            
        end
        
        freq_OI = freq_wlt>.8 & freq_wlt<19;
        % plot ITPC
        subplot(plh, plw, subplotno(plw,a,1))
        surf(time_wlt, freq_wlt(freq_OI), squeeze(nanmean(comb_itpc(1,:,:,:),2)));set(gcf,'renderer','zbuffer');
        axis xy
        set(gca, 'FontSize',14,'FontWeight','bold');
        view(0,90); axis tight;
        hold on
        shading interp;
        plot3([0 0],ylim,[2500 2500],'k');
        caxis([0.03 0.09])
        colormap(master_ColorMaps('plasma'))
        xlim([-.4 .8])
        xticks(-.4:.4:.8)
        yticks([1,4,8,12])
        ylim([3 13])
%         c=colorbar('southoutside');
%         c.Label.String = 'ITPC values';
%         c.Ticks=0:.04:.12;

        % max dots
        ml=1:12; % all dots
        plot3(-1./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color','k');
        plot3(1./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color','k');
        plot3(2./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color','k');
        plot3(3./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color','k');
        plot3(4./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color',[0 0 0]);
        ml=4:8; % only theta freq range
        plot3(-1./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color',fc(1,:));
        plot3(1./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color',fc(2,:));
        plot3(2./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color',fc(3,:));
        plot3(3./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color',fc(4,:));
        plot3(4./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color',[0 0 0]);
        
        ylim([2 13])
        
%         ylim([freq_wlt(find(freq_OI==1,1,'first')) freq_wlt(find(freq_OI==1,1,'last'))])
%         title(['ITPC - ' num2str(size(pE_hfa,1)) ' peakEnv events']);
        ylabel('Frequency (Hz)');
        xlabel('Time (s)');
        
        % for only theta, re-arrange the data
        itpc_gr_theta=cell(1,size(itpc_gr,2));
        for ttt1 = 1:size(itpc_gr,1)
            for ttt2 = 1:size(itpc_gr,2)
            itpc_gr_theta{1,ttt2} = vertcat(itpc_gr_theta{1,ttt2},itpc_gr{ttt1,ttt2});
            end
        end
        itpc_gr_theta{1,1}=mean(itpc_gr_theta{1,1},1);
        itpc_gr_theta{1,2}=mean(itpc_gr_theta{1,2},1);
        itpc_gr_theta{1,3}=mean(itpc_gr_theta{1,3},1);
        itpc_gr_theta{1,4}=mean(itpc_gr_theta{1,4},1);

        % plot theta only using separate rain clouds
        subplot(plh, plw, subplotno(plw,a,2))
        h=rm_raincloud(itpc_gr_theta',[.1 .1 .1],0);
        for i=1:length(dim2name)
            h.p{i}.FaceColor         = fc(i,:);
            h.s{i}.MarkerFaceColor   = fc(i,:);
            h.m(i).MarkerFaceColor   = fc(i,:);
            h.s{i}.YData = h.s{i}.YData + ((h.s{i}.YData - mean(h.s{i}.YData))*1.5);
            h.s{i}.SizeData=50;
        end
        ylims=ylim;
        xlim([0 .28])
        xticks(0:0.05:.2)
        set(gca, 'FontSize',14,'FontWeight','bold');
        box off
        %             ylim(ylims)
        %             ylim([-20 200])
        xlabel('ITPC');
        ylabel('Theta Cycles');

        %% significance
        load(fullfile(cd,'Analyses_1cycleResponsiveElecs',[curr_area_OI{a}, '_1st_cycResp_stats.mat']),'rmANOVA_res','posthoc_res')

        % add the significance lines
        yss = yticks;positions = yss(end:-1:1);
        % prepare for significance lines
        pos=[];
        for t = [1:3,5]%1:size(posthoc_res,1)
            pos(end+1,1)=positions(posthoc_res.Time_1(t));
            pos(end,2)=positions(posthoc_res.Time_2(t));
            pos(end,3)=posthoc_res.pValue(t);
            if any(pos(end,1)==pos(1:end-1,2) & pos(end,2)==pos(1:end-1,1)) % if it has already been assigned
                pos(end,:)=[];
            end
        end
        M=4;
        multf = 1.7;
        yx=xlim;
        xlim([yx(1) yx(2)*multf]);yx=xlim;
        norm_y=(yx(2)-yx(1))/20;
        decr_i=1;
        for i = 1:size(pos,1)
            if pos(i,end)<0.05
                ccol = 'r';
            else
                ccol = 'k';
            end
            s=plot([yx(2) - decr_i*norm_y, yx(2) - decr_i*norm_y],[pos(i,1:2)],ccol);
            text(yx(2) - decr_i*norm_y + norm_y/2,(pos(i,1)+pos(i,2))/2,sprintf('%.3f',pos(i,end)),'Color',ccol,'HorizontalAlignment','center')
            set(get(get(s,'Annotation'),'LegendInformation'),'IconDisplayStyle','off');
            decr_i=decr_i+1;
            if decr_i >= (M*(M-1)/2) +1
                decr_i=1;
            end
        end

    end
    % main title
%     sgtitle({['ITPC comparison for ' num2str(length(newData)) ' subjects'];''}, 'FontSize',16,'FontWeight','bold')
    
    % Save the figure
    print(fullfile(save_folder,[strjoin(curr_area_OI,'-'), '_ITPC_theta.jpg']),'-djpeg','-r300')
    close all
end

%% create a colormap
figure('Units','normalized','Position',[0 0 .5 1])
c=colorbar;
colormap(master_ColorMaps('plasma'))
c.Ticks = [0,0.33,.66,1];
c.TickLabels = 0.03:0.02:0.09;

c.Location = 'eastoutside';
c.Position = [.93 0.1099 0.025 0.8156];
c.Label.String = 'ITPC values';
c.Label.Rotation=90;
set(gca, 'FontSize',16,'FontWeight','bold');
c.Label.Position = [-.9,0.5000,0];
c.Label.FontSize=20;

print(fullfile(save_folder,[strjoin(curr_area_OI,'-'), '_ITPCtheta_colorbar.jpg']),'-djpeg','-r300')
