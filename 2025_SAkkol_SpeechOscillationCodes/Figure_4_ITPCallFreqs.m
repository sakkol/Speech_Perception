%% Figure 4: plotting ITPC in different cycles across all individuals and all frequency bands 
plw=2;
area_OI_dtl = {'HG','aSTG','pSTG'};
area_OI = {'HG','STG'};
fc = master_ColorMaps('roma',4);

% load neural data in FT and stim info
load('NeuralData.mat')
ElecLoc=readtable('ElecLoc.xlsx');
save_folder = fullfile(cd,'Figure_4');

freqs = [4 9;9 13;13 35;35 100];
freqnames = cellstr(strcat(string(freqs(:,1)),'-',string(freqs(:,2)),'Hz'));

for aOI = 2%1:2
    if aOI == 1
        curr_area_OI = area_OI_dtl;
        selarea = 'Area_dtl';
    else
        curr_area_OI = area_OI;
        selarea = 'Area';
    end
    plh=length(freqs);
    itpc_gr_allFreqs=cell(length(curr_area_OI),4,length(freqs));
    
    for a = 1:length(curr_area_OI)
        
        figure('Units','normalized','Position', [0 0  .55 1]);
        % Running for different frequencies
        for ff = 1:size(freqs,1)
            
            comb_itpc=[];
            comb_erp_pR = [];
            comb_erp_pE = [];
            for s=1:length(newData)
                curr_data = newData{s};
                
                % load input
                load(fullfile(res_dir,curr_data.subj,'acousticEvents_neuraldata',[curr_data.subj, '_acousticEvents_neuraldata.mat']),'pE_hfa','pR_erp','pE_erp','time_erp','itpc','time_wlt','freq_wlt');
                
                % where electrodes are:
                elecarea=ElecLoc(strcmp(ElecLoc.Subject,newData{s}.subj),:);
                elecs_OI = elecarea(ismember(elecarea.(selarea),curr_area_OI{a}),:);
                elecs_ind = ismember(curr_data.label,elecs_OI.Label);
                if sum(elecs_ind) < 1, continue,end
                
                comb_itpc = cat(2,comb_itpc,itpc(2,elecs_ind,freq_wlt>freqs(ff,1)-1 & freq_wlt < freqs(ff,2)+1,:));
                comb_erp_pR = cat(2,comb_erp_pR,mean(pR_erp(:,elecs_ind,:),1));
                comb_erp_pE = cat(2,comb_erp_pE,mean(pE_erp(:,elecs_ind,:),1));
                
                % prepare ITPC for ANOVA plot
                cycle_OI = [[-1 0];[0 1];[1 2];[2 3]];dim2name = {'-1cyc','+1cyc','+2cyc','+3cyc'};
                freq_OI = freq_wlt(freq_wlt>freqs(ff,1) & freq_wlt < freqs(ff,2));
                
                if s==1,itpc_gr=cell(length(freq_OI),length(cycle_OI));end
                for f = 1:length(freq_OI)
                    for c = 1:length(cycle_OI)
                        tmp=cycle_OI(c,:)./freq_OI(f);
                        time_OI = tmp(1)<time_wlt & time_wlt<tmp(2);
                        
                        itpc_gr{f,c}=horzcat(itpc_gr{f,c},squeeze(nanmean(itpc(2,elecs_ind,freq_wlt==freq_OI(f),time_OI),4)));
                    end
                    dim1name{f} = [ num2str(freq_OI(f)) 'Hz'];
                end
                
            end
            
            freq_OI = freq_wlt>freqs(ff,1)-1 & freq_wlt < freqs(ff,2)+1;
            % plot ITPC
            subplot(plh, plw, subplotno(plw,ff,1))
            surf(time_wlt, freq_wlt(freq_OI), squeeze(nanmean(comb_itpc(1,:,:,:),2)));set(gcf,'renderer','zbuffer');
            axis xy
            set(gca, 'FontSize',13,'FontWeight','bold');
            view(0,90); axis tight;
            hold on
            shading interp;
            plot3([0 0],ylim,[2500 2500],'k');
%             caxis([0 0.2])
            colormap(master_ColorMaps('plasma'))
            c=colorbar('westoutside');
            c.Label.String = 'ITPC values';
            
            % max lines
            ml=(freqs(ff,1)):(freqs(ff,2));
            plot3(-1./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color',fc(1,:));
            plot3(1./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color',fc(2,:));
            plot3(2./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color',fc(3,:));
            plot3(3./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color',fc(4,:));
            plot3(4./ml,ml,1500*ones(1,length(ml)),'.','MarkerSize',20,'Color',[0 0 0]);
            
            xlim([-1/ml(1)-0.1 3/ml(1)+0.1]);if 3/ml(1)+0.1>0.5,xlim([-1/ml(1)-0.1 .8]),end
            ylim([freq_wlt(find(freq_OI==1,1,'first')) freq_wlt(find(freq_OI==1,1,'last'))])
            ylabel('Frequency (Hz)');
            xlabel('Time (s)');
            
            % for averaging
            for ttt1 = 1:size(itpc_gr,1)
                for ttt2 = 1:size(itpc_gr,2)
                    itpc_gr_allFreqs{a,ttt2,ff} = vertcat(itpc_gr_allFreqs{a,ttt2,ff},itpc_gr{ttt1,ttt2});
                end
            end
            itpc_gr_allFreqs{a,1,ff}=mean(itpc_gr_allFreqs{a,1,ff},1);
            itpc_gr_allFreqs{a,2,ff}=mean(itpc_gr_allFreqs{a,2,ff},1);
            itpc_gr_allFreqs{a,3,ff}=mean(itpc_gr_allFreqs{a,3,ff},1);
            itpc_gr_allFreqs{a,4,ff}=mean(itpc_gr_allFreqs{a,4,ff},1);
            
            % Without Box, separate rain clouds
            subplot(plh, plw, subplotno(plw,ff,2))
            h=rm_raincloud(squeeze(itpc_gr_allFreqs(a,:,ff))',[.1 .1 .1],0);
            for i=1:length(dim2name)
                h.p{i}.FaceColor         = fc(i,:);
                h.s{i}.MarkerFaceColor   = fc(i,:);
                h.m(i).MarkerFaceColor   = fc(i,:);
                h.s{i}.YData = h.s{i}.YData + ((h.s{i}.YData - mean(h.s{i}.YData))*1.5);
                h.s{i}.SizeData=50;
            end
            ylims=ylim;
            set(gca, 'FontSize',14,'FontWeight','bold');
            box off
            xlabel('ITPC');
            if ff==1
                ylabel('Theta (4-9 Hz) Cycles');
            elseif ff==2
                ylabel('Alpha (9-13 Hz) Cycles');
            elseif ff==3
                ylabel('Beta (13-35 Hz) Cycles');
            elseif ff==4
                ylabel('Gamma (35-100 Hz) Cycles');
            end
            itpc_gr_allFreqs{a,1,ff}=log(itpc_gr_allFreqs{a,1,ff});
            itpc_gr_allFreqs{a,2,ff}=log(itpc_gr_allFreqs{a,2,ff});
            itpc_gr_allFreqs{a,3,ff}=log(itpc_gr_allFreqs{a,3,ff});
            itpc_gr_allFreqs{a,4,ff}=log(itpc_gr_allFreqs{a,4,ff});
            
        end
        
        print(fullfile(save_folder,[curr_area_OI{a}, '_edgeLocked_ITPC_allFreqs.jpg']),'-djpeg','-r300')
        
    end
    
    % plot quick and dirty figure 
    figure('Units','normalized','Position', [0 0  .4 1]);
    [rmANOVA_res,posthoc_res0,posthoc_res1,posthoc_res2] = box_scatter_rmanova2_multsample(itpc_gr_allFreqs,curr_area_OI,dim2name,freqnames,1);
    % main title
    sgtitle({['ITPC comparison for ' num2str(length(newData)) ' subjects for elecs in ' strjoin(curr_area_OI,'-')];''}, 'FontSize',16,'FontWeight','bold')
    
    % Save the figure
    print(fullfile(save_folder,[strjoin(curr_area_OI,'_'), '_edgeLocked_ITPC_rmanova2mult.jpg']),'-djpeg','-r300')
    save(fullfile(save_folder,[strjoin(curr_area_OI,'_'), '_edgeLocked_ITPC_rmanova2mult.mat']),'rmANOVA_res','posthoc_res0','posthoc_res1','posthoc_res2')
    close all
end
