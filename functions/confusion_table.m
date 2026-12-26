function T = confusion_table(CMk, CMv, C)
% CONFUSION_TABLE Pooled confusion matrices as a table (one row per expert stage).
R = cell(numel(CMk), 1);
for k = 1:numel(CMk)
    p = split(CMk(k), "|"); cm = CMv{k};
    rows = {};
    for i = 1:5
        rows(end+1, :) = [{p(1), p(2), p(end), string(C.STAGE_NAMES{i})}, num2cell(cm(i, :))]; %#ok<AGROW>
    end
    R{k} = rows;
end
T = cell2table(vertcat(R{:}), 'VariableNames', [{'Window','Classifier','Unit','ExpertStage'}, strcat('Pred_', C.STAGE_NAMES)]);
T = cells2strings(T);
end
