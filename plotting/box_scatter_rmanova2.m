function [rmANOVA_res, posthoc_res,mauchly_test_res] = box_scatter_rmanova2(data_cell,dim1name,dim2name,ifstats,colormapname)
% This function receives data in a cell, each cell having one group
% of data. dim1name and dim2name are the cells containing the names of each
% group in rows and columns, respectively. Optionally it conducts two-way
% repeated measures ANOVA statistics between groups and plots the
% significance.
% Serdar Akkol, Human Brain Mapping Lab, Feinstein Institutes for Medical
% Research
% June 2020.

% Get sizes
M=size(data_cell,2); % columns
L=size(data_cell,1); % rows

% Calculate the positions of the boxes
positions=1:0.25:M*L*0.25+1+0.25*L;
positions(1:M+1:end)=[];

% Extract data and label it in the group correctly
x=[];
boxgroup=[];group_pos=[];anovatbl=[];anovagroup=cell(1,2);fvarnames=[];
for ii=1:L
    for jj=1:M
        aux=data_cell{ii,jj}(:);if isempty(aux),aux=NaN;end
        x=vertcat(x,aux(:));
        anovatbl = horzcat(anovatbl,aux(:));
        fvarnames = horzcat(fvarnames,{['V' num2str(size(anovatbl,2))]});
        boxgroup=vertcat(boxgroup,ones(size(aux(:)))*jj+(ii-1)*M);
        anovagroup{1}=vertcat(anovagroup{1},dim1name(ii));
        anovagroup{2}=vertcat(anovagroup{2},dim2name(jj));
        group_pos=vertcat(group_pos,ones(size(aux(:)))*positions(subplotno(M,ii,jj)));
    end
end

%% Plot the boxplot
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
l=legend(dim2name,'Location','southoutside');l.NumColumns=length(dim2name);
set(gca,'FontSize',10)

%% Stats part
rmANOVA_res=[];posthoc_res=[];mauchly_test_res=[];
if ifstats
    tanovatbl = array2table(anovatbl, 'VariableNames',fvarnames);
    within = table(anovagroup{1}, anovagroup{2}, 'VariableNames', {'factor1','factor2'});
    % ANOVA statistics
    % fit the repeated measures model
    rm = fitrm(tanovatbl,[fvarnames{1} '-' fvarnames{end} '~1'],'WithinDesign',within);
    [rmANOVA_res] = ranova(rm, 'WithinModel','factor1*factor2');
    
    % check for sphericity
    mauchly_test_res = mauchly(rm);
    if mauchly_test_res.pValue < 0.05 % need to correct for sphericity
        text(0.5,1,['Sphericity corrected; p-value = ' num2str(rmANOVA_res.pValueGG(1))],'Units','normalized','HorizontalAlignment','center')
        do_multcomp = rmANOVA_res.pValueGG(1) < 0.05;
    else
        text(0.5,1,['Sphericity holds; p-value = ' num2str(rmANOVA_res.pValue(1))],'Units','normalized','HorizontalAlignment','center')
        do_multcomp = rmANOVA_res.pValue(1) < 0.05;
    end
    
    % if rm-anova is significant
    if do_multcomp
        posthoc_res = multcompare(rm,'factor2','By','factor1','ComparisonType','bonferroni');
        
        % prepare for significance lines
        pos=[];
        for t = 1:size(posthoc_res,1)
            pos(end+1,1)=positions((find(strcmp(dim1name,posthoc_res.factor1{t}))-1)*M + find(strcmp(dim2name,posthoc_res.factor2_1{t})));
            pos(end,2)=positions((find(strcmp(dim1name,posthoc_res.factor1{t}))-1)*M + find(strcmp(dim2name,posthoc_res.factor2_2{t})));
            pos(end,3)=posthoc_res.pValue(t);
            if any(pos(end,1)==pos(1:end-1,2) & pos(end,2)==pos(1:end-1,1)) % if it has already been assigned
                pos(end,:)=[];
            end
        end
        
        % plot significance
        if M <= 3 % how tall the plot should be
            multf = 1.2;
        else
            multf = 1.7;
        end
        y=ylim;
        ylim([y(1) y(2)*multf]);y=ylim;
        norm_y=(y(2)-y(1))/20;
        decr_i=1;
        for i = 1:size(pos,1)
            if pos(i,end)<0.05
                ccol = 'r';
            else
                ccol = 'k';
            end
            s=plot([pos(i,1:2)],[y(2) - decr_i*norm_y, y(2) - decr_i*norm_y],ccol);
            text((pos(i,1)+pos(i,2))/2,y(2) - decr_i*norm_y + norm_y/2,sprintf('%.3f',pos(i,end)),'Color',ccol,'HorizontalAlignment','center')
            set(get(get(s,'Annotation'),'LegendInformation'),'IconDisplayStyle','off');
            decr_i=decr_i+1;
            if decr_i >= (M*(M-1)/2) +1
                decr_i=1;
            end
        end
    end
end

end