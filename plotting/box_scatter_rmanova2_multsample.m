function [rmANOVA_res,posthoc_res0,posthoc_res1,posthoc_res2,mauchly_test_res] = box_scatter_rmanova2_multsample(data_cell,dim1name,dim2name,dim3name,ifstats,colormapname)
% This function receives data in a cell, each cell having one group
% of data. dim1name and dim2name are the cells containing the names of each
% group in rows and columns, respectively. Optionally it conducts multiple
% samples two-way repeated measures ANOVA statistics between groups and
% plots the significance.
% Serdar Akkol, Human Brain Mapping Lab, Feinstein Institutes for Medical
% Research
% April 2021.

% Get sizes
M=size(data_cell,2); % 2nd dim: repeated measure dimension
L=size(data_cell,1); % 1st dim: first predictor/grouping variable
K=size(data_cell,3); % 3rd dim: second predictor/grouping variable

% Calculate the positions of the boxes
positions=1:0.25:M*L*0.25+1+0.25*L;
positions(1:M+1:end)=[];

% Extract data and label it in the group correctly
anovatbl=[];
fvarnames=[];
groupingvar1=[];groupingvar2=[];
for jj=1:M
    tmp=[];
    for ii=1:L
        for tt=1:K
            tmp = vertcat(tmp,[data_cell{ii,jj,tt}]');
            if jj==1
                groupingvar1 = vertcat(groupingvar1,repmat(dim1name(ii),length(data_cell{ii,jj,tt}),1));
                groupingvar2 = vertcat(groupingvar2,repmat(dim3name(tt),length(data_cell{ii,jj,tt}),1));
            end
        end
    end
    anovatbl = horzcat(anovatbl,tmp);
    fvarnames = horzcat(fvarnames,{['V' num2str(size(anovatbl,2))]});
end



%% Stats part
rmANOVA_res=[];posthoc_res1=[];posthoc_res2=[];mauchly_test_res=[];
if ifstats
    tanovatbl = [cell2table(groupingvar1), cell2table(groupingvar2) array2table(anovatbl, 'VariableNames',fvarnames)];
    Time = table((1:length(fvarnames))','VariableNames',{'Time'});
    % ANOVA statistics
    % fit the repeated measures model
    rm = fitrm(tanovatbl,[fvarnames{1} '-' fvarnames{end} '~groupingvar1*groupingvar2'],'WithinDesign',Time);
    % test for within subject ANOVA
    [rmANOVA_res] = ranova(rm);
    
    % check for sphericity
    mauchly_test_res = mauchly(rm);
    subplot(K,1,1);hold on
    if mauchly_test_res.pValue < 0.05 % need to correct for sphericity
        text(0.5,1,['Repeated measures - Sphericity corrected; p-value = ' num2str(rmANOVA_res.pValueGG(1))],'Units','normalized','HorizontalAlignment','center')
        do_multcomp = rmANOVA_res.pValueGG(1) < 0.01;
    else
        text(0.5,1,['Repeated measures - Sphericity holds; p-value = ' num2str(rmANOVA_res.pValue(1))],'Units','normalized','HorizontalAlignment','center')
        do_multcomp = rmANOVA_res.pValue(1) < 0.01;
    end
    text(0.5,.95,['First grouping effect p-value = ' num2str(rmANOVA_res.pValue(2))],'Units','normalized','HorizontalAlignment','center')
    text(0.5,.9,['Second grouping p-value = ' num2str(rmANOVA_res.pValue(3))],'Units','normalized','HorizontalAlignment','center')
    text(0.5,.85,['Interaction p-value = ' num2str(rmANOVA_res.pValue(3))],'Units','normalized','HorizontalAlignment','center')
    
    % if rm-anova is significant
    if do_multcomp
        groupcomb = strcat(groupingvar1,'-',groupingvar2);
        tanovatbl = [cell2table(groupingvar1), cell2table(groupingvar2), cell2table(groupcomb) array2table(anovatbl, 'VariableNames',fvarnames)];
        tmp = fitrm(tanovatbl,[fvarnames{1} '-' fvarnames{end} '~groupcomb'],'WithinDesign',Time);
        posthoc_res0 = multcompare(tmp,'Time','by','groupcomb','ComparisonType','bonferroni');
        
        posthoc_res1 = multcompare(rm,'groupingvar1','by','groupingvar2','ComparisonType','bonferroni');
        posthoc_res2 = multcompare(rm,'groupingvar2','by','groupingvar1','ComparisonType','bonferroni');
    else
        posthoc_res0=[];
        posthoc_res1=[];
        posthoc_res2=[];
end


%% Plot
for tt=1:K
    x=[];
    boxgroup=[];
    group_pos=[];
    for ii=1:L
        for jj=1:M
            if size(data_cell{ii,jj,tt},2)==1,data_cell{ii,jj,tt}=data_cell{ii,jj,tt}';end
            aux=data_cell{ii,jj,tt}(:);if isempty(aux),aux=NaN;end
            x=vertcat(x,aux(:));
            boxgroup=vertcat(boxgroup,ones(size(aux(:)))*jj+(ii-1)*M);
            group_pos=vertcat(group_pos,ones(size(aux(:)))*positions(subplotno(M,ii,jj)));
        end
    end
    
    %% Plot the boxplot
    subplot(K,1,tt)
    boxplot(x,boxgroup, 'positions', positions);
    hold on
    
    % plot the individual data points as scatter plot
    for i=positions
        s=scatter(group_pos(group_pos==i)',x(group_pos==i)','filled','jitter','on','MarkerFaceColor','k','jitterAmount', 0.03);
        set(get(get(s,'Annotation'),'LegendInformation'),'IconDisplayStyle','off');
    end
    % Set the Xlabels
    aux=reshape(positions,M,[]);
    labelpos = sum(aux,1)./M;
    set(gca,'xtick',labelpos)
    set(gca,'xticklabel',dim1name);

    % Get some colors
    if ~exist('colormapname','var') || isempty(colormapname)
        cmaps = master_ColorMaps('hawaii',M);
    else
        cmaps = master_ColorMaps(colormapname,M);
    end
    cmaps=[cmaps,ones(M,1)*0.5];
    colors=repmat(cmaps, L, 1);
    
    % Apply colors
    h = findobj(gca,'Tag','Box');
    for jj=length(h):-1:1
        patch(get(h(jj),'XData'),get(h(jj),'YData'),colors(jj,1:3),'FaceAlpha',colors(jj,4));
    end
    
    % Set legend
    l=legend(dim2name,'Location','bestoutside');%l.NumColumns=length(dim2name);
    set(gca,'FontSize',10)
    
    % Title of this grouping var
    title(dim3name{tt})
    
    % prepare for significance lines
    curr_posthoc = posthoc_res0(contains(posthoc_res0.groupcomb,dim3name{tt}),:);
    grouping1 = cellfun(@(x)x{1,1},cellfun(@(x)strsplit(x,'-'),curr_posthoc.groupcomb,'UniformOutput',false),'UniformOutput',false);
    curr_posthoc = [curr_posthoc, cell2table(grouping1)];
    pos=[];
    for t = 1:size(curr_posthoc,1)
        pos(end+1,1)=positions((find(contains(dim1name,curr_posthoc.grouping1{t}))-1)*M + find(1:length(dim2name)==curr_posthoc.Time_1(t)));
        pos(end,2)=positions((find(contains(dim1name,curr_posthoc.grouping1{t}))-1)*M + find(1:length(dim2name)==curr_posthoc.Time_2(t)));
        pos(end,3)=curr_posthoc.pValue(t);
        if any(pos(end,1)==pos(1:end-1,2) & pos(end,2)==pos(1:end-1,1)) % delete if it has already been assigned
            pos(end,:)=[];
        end
    end
    
    % plot significance
    if M <= 3 % how tall the plot should be
        multf = .2;
    else
        multf = .7;
    end
    y=ylim;
    ylim([y(1) y(2)+abs(y(2)*multf)]);y=ylim;
    norm_y=(y(2)-y(1))/20;
    decr_i=1;
    for i = 1:size(pos,1)
        if pos(i,end)<0.01
            ccol = 'r';
        else
            ccol = 'k';
        end
        s=plot(pos(i,1:2),[y(2) - decr_i*norm_y, y(2) - decr_i*norm_y],ccol);
        text((pos(i,1)+pos(i,2))/2,y(2) - decr_i*norm_y + norm_y/2,sprintf('%.3f',pos(i,end)),'Color',ccol,'HorizontalAlignment','center')
        set(get(get(s,'Annotation'),'LegendInformation'),'IconDisplayStyle','off');
        decr_i=decr_i+1;
        if decr_i >= (M*(M-1)/2) +1
            decr_i=1;
        end
    end
    
end

end