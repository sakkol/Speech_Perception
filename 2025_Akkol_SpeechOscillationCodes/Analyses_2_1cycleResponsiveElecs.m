%% Analyses: Comparing phase distribution between -1 and +1 cycles > selecting those that are significantly different > plotting those electrodes
plw=5;
cmap_vals = master_ColorMaps('plasma');
area_OI_dtl = {'HG','aSTG','pSTG'};
area_OI = {'HG','STG'};

% load neural data in FT and electrode info
load('NeuralData.mat')
ElecLoc=readtable('ElecLoc.xlsx');
save_folder = fullfile(cd,'Analyses_1cycleResponsiveElecs');
if ~exist(save_folder,'dir'),mkdir(save_folder),end

for aOI = 1:2
    figure('Units','normalized','Position', [0 0  .8 1]);
    if aOI == 1
        curr_area_OI = area_OI_dtl;
        selarea = 'Area_dtl';
    else
        curr_area_OI = area_OI;
        selarea = 'Area';
    end
    plh=length(curr_area_OI);
    
    for a = 1:length(curr_area_OI)
                
        comb_itpc=[];
        subj_elec = cell(length(newData),2);
        
        for s=1:length(newData)
            curr_data = newData{s};
            subj_elec{s,1} = curr_data.subj;
            
            % load input
            load(fullfile(res_dir,curr_data.subj,'acousticEvents_neuraldata',[curr_data.subj, '_acousticEvents_neuraldata.mat']),'pR_tf','time_wlt','freq_wlt','itpc');

            cycle_OI = [[-1 0];[0 1];[1 2];[2 3]];dim2name = {'-1cyc','+1cyc','+2cyc','+3cyc'};
            freq_OI = freq_wlt(freq_wlt>4 & freq_wlt < 9);
            
            % where electrodes are:
            elecarea=ElecLoc(strcmp(ElecLoc.Subject,newData{s}.subj),:);
            elecs_OI = elecarea(ismember(elecarea.(selarea),curr_area_OI{a}),:);
            elecs_ind = ismember(curr_data.label,elecs_OI.Label);
            if sum(elecs_ind) < 1, continue,end
            
            % run Rayleigh statistics if each electrode shows a difference
            % FROM addRayleigh_to_ft: Rayleigh test, angular mean and sd (put in same var)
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
                
            comb_itpc = cat(2,comb_itpc,itpc(1,elecs_ind,freq_wlt>1.8 & freq_wlt<9,:));
            
            % prepare ITPC for ANOVA plot
            if s==1,itpc_gr=cell(length(freq_OI),length(cycle_OI));end
            for f = 1:length(freq_OI)
                for c = 1:length(cycle_OI)
                    tmp=cycle_OI(c,:)./freq_OI(f);
                    time_OI = tmp(1)<time_wlt & time_wlt<tmp(2);
                    
                    itpc_gr{f,c}=horzcat(itpc_gr{f,c},squeeze(nanmean(itpc(1,elecs_ind,freq_wlt==freq_OI(f),time_OI),4)));
                end
                dim1name{f} = [ num2str(freq_OI(f)) 'Hz'];
            end
            
            % collect the electrode names
            subj_elec{s,2} = curr_data.label(elecs_ind);
            
        end
        
        freq_OI = freq_wlt>1.8 & freq_wlt<9;
        % plot quick and dirty ITPC
        subplot(plh, plw, subplotno(plw,a,1))
        surf(time_wlt, freq_wlt(freq_OI), squeeze(nanmean(comb_itpc(1,:,:,:),2)));set(gcf,'renderer','zbuffer');
        axis xy
        set(gca, 'FontSize',13,'FontWeight','bold');
        view(0,90); axis tight;
        hold on
        shading interp;
        plot3([0 0],ylim,[2500 2500],'k');
        clim([0 0.2])
        colormap(cmap_vals)
        c=colorbar('southoutside');
        c.Label.String = 'ITPC values';
        
        % max lines
        ml=1:12;
        plot3(1./ml,ml,1500*ones(1,length(ml)),'k.','MarkerSize',20);
        plot3(-1./ml,ml,1500*ones(1,length(ml)),'k.','MarkerSize',20);
        plot3(2./ml,ml,1500*ones(1,length(ml)),'k.','MarkerSize',20);
        plot3(3./ml,ml,1500*ones(1,length(ml)),'k.','MarkerSize',20);
        plot3(4./ml,ml,1500*ones(1,length(ml)),'k.','MarkerSize',20);
        
        xlim([time_wlt(1) time_wlt(end)])
        ylim([freq_wlt(find(freq_OI==1,1,'first')) freq_wlt(find(freq_OI==1,1,'last'))])
        title(['ITPC - ' num2str(size(pR_tf,1)) ' peakRate events']);
        ylabel('Frequency (Hz)');
        xlabel('Time (s)');
        
        % plot box-scatter-anova
        subplot(plh, plw, subplotno(plw,a,2):subplotno(plw,a,4))
        box_scatter_rmanova2(itpc_gr,dim1name,dim2name,0)
        title([num2str(size(comb_itpc,2)) ' ' curr_area_OI{a} ' elecs ITPC values in different frequencies and peakRate locked cycles'])
        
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

        % plot theta only
        subplot(plh, plw, subplotno(plw,a,5))
        [rmANOVA_res,posthoc_res] = box_scatter_rmanova1(itpc_gr_theta,'Theta-band',dim2name,1);
        title({'Averaged ITPC for each electrode';'in theta band (4-9Hz) across cycles'})
        
        % save the electrode names
        save(fullfile(save_folder,[curr_area_OI{a}, '_1st_cycResp_elecs.mat']),'subj_elec')
        save(fullfile(save_folder,[curr_area_OI{a}, '_1st_cycResp_stats.mat']),'rmANOVA_res','posthoc_res')
    end
    % main title
    sgtitle({['ITPC comparison for ' num2str(length(newData)) ' subjects'];''}, 'FontSize',16,'FontWeight','bold')
    
    % Save the figure and electrode names
    print(fullfile(save_folder,[strjoin(curr_area_OI,'-'), '_1st_cycResp.jpg']),'-djpeg','-r300')
    close all
end
