% Load data
AccrTable = readtable('Accuracy_Table.xlsx', 'Sheet','Sheet4');

% Convert to categorical
AccrTable.Participant = categorical(AccrTable.Participant);
AccrTable.stimDelay   = categorical(AccrTable.stimDelay);
AccrTable.stimType    = categorical(AccrTable.stimType);
AccrTable.stimSide    = categorical(AccrTable.stimSide);

% Create combined experimental condition 
AccrTable.Condition = categorical(strcat(string(AccrTable.stimType), "_", string(AccrTable.stimDelay)) );

% Optional: set a meaningful reference level
AccrTable.Condition = reordercats(AccrTable.Condition, ...
    ["noStim_noStim", ...
     "epicranial_stim50ms", "bolt_stim50ms", ...
     "epicranial_stim200ms", "bolt_stim200ms"]);

% -------------------------------------------------------------------------
% Linear mixed-effects model
% Fixed effect: Condition
% Random effect: Participant
% -------------------------------------------------------------------------
lmm = fitlme(AccrTable, 'accuracy ~ Condition + (1|Participant)');

% Display model results
disp(lmm);


%% Plot the results
% figure;
% plotEffects(lmm);
% title('Main Effects and Interaction Plot');

% Residual analysis
figure;
plotResiduals(lmm);
title('Residual Analysis');

% Random effects analysis
re = randomEffects(lmm);
figure;
bar(re);
title('Random Effects by Participant');
xlabel('Participant');
ylabel('Random Effect Estimate');

% Print model comparison information
disp('Model comparison information:');
disp(['AIC: ' num2str(lmm.ModelCriterion.AIC)]);
disp(['BIC: ' num2str(lmm.ModelCriterion.BIC)]);
disp(['Log Likelihood: ' num2str(lmm.LogLikelihood)]);

%% Comparing the stimulation delay: 50ms vs no-stim and 200ms vs no-stim
C_50vsNo = [ ...
    0, ...   % Intercept
    0.5, ... % epicranial_50
    0.5, ... % bolt_50
    0, ...
    0
];
C_200vsNo = [ ...
    0, ...
    0, ...
    0, ...
    0.5, ...
    0.5
];

[p50, F50, df1_50, df2_50] = coefTest(lmm, C_50vsNo);
[p200, F200, df1_200, df2_200] = coefTest(lmm, C_200vsNo);

fprintf('50 ms vs NoStim: F(%d,%d)=%.3f, p=%.4f\n', df1_50, df2_50, F50, p50);
fprintf('200 ms vs NoStim: F(%d,%d)=%.3f, p=%.4f\n', df1_200, df2_200, F200, p200);

%% Comparing stimulation type: epicranial vs no-stim and bolt vs no-stim
C_epic_vs_No = [ ...
    0, ...    % Intercept
    0.5, ...  % epicranial_50
    0, ...
    0.5, ...  % epicranial_200
    0
];
C_bolt_vs_No = [ ...
    0, ...
    0, ...
    0.5, ...  % bolt_50
    0, ...
    0.5      % bolt_200
];
[p_epic, F_epic, df1_e, df2_e] = coefTest(lmm, C_epic_vs_No);
[p_bolt, F_bolt, df1_b, df2_b] = coefTest(lmm, C_bolt_vs_No);
% [p_diff, F_diff, df1_d, df2_d] = coefTest(lmm, C_epic_vs_bolt);

fprintf('Epicranial vs NoStim: F(%d,%d)=%.3f, p=%.4f\n', df1_e, df2_e, F_epic, p_epic);
fprintf('Bolt vs NoStim:       F(%d,%d)=%.3f, p=%.4f\n', df1_b, df2_b, F_bolt, p_bolt);
% fprintf('Epicranial vs Bolt:   F(%d,%d)=%.3f, p=%.4f\n', df1_d, df2_d, F_diff, p_diff);
