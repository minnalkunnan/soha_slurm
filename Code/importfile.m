function fileout = importfile(filename,type)
    if strcmp('n',type)
        opts = delimitedTextImportOptions("NumVariables", 2);
        opts.VariableNames = ["VarName1", "VarName2"];
        opts.VariableTypes = ["double", "double"];
    elseif strcmp('e',type)
        opts = delimitedTextImportOptions("NumVariables", 3);
        opts.VariableNames = ["VarName1", "VarName2", "VarName3"];
        opts.VariableTypes = ["double", "double", "double"];
    elseif strcmp('BC',type)
        opts = delimitedTextImportOptions("NumVariables", 3);
        opts.VariableNames = ["VarName1", "VarName2", "VarName3"];
        opts.VariableTypes = ["double", "double", "double"];
    elseif strcmp('e_csv',type)
        opts = delimitedTextImportOptions("NumVariables", 4);
        opts.VariableNames = ["Var1", "VarName2", "VarName3", "VarName4"];
        opts.SelectedVariableNames = ["Var1", "VarName2", "VarName3"];
        opts.VariableTypes = ["double", "double", "double", "double"];
        % opts = setvaropts(opts, "Var1", "WhitespaceRule", "preserve");
        % opts = setvaropts(opts, "Var1", "EmptyFieldRule", "auto");
    elseif strcmp('gamma',type)
        opts = delimitedTextImportOptions("NumVariables", 1);
        opts.VariableNames = "VarName1";
        opts.VariableTypes = "double";
    elseif strcmp('nBC',type)
        opts = delimitedTextImportOptions("NumVariables", 3);
        opts.VariableNames = ["VarName1", "VarName2", "VarName3"];
        opts.VariableTypes = ["double", "double", "double"];
    end

    % Import the data
    opts.DataLines = [1, Inf];
    opts.ExtraColumnsRule = "ignore";
    opts.EmptyLineRule = "read";
    opts.ExtraColumnsRule = "ignore";
    opts.EmptyLineRule = "read";
    opts.Delimiter = ",";
    fileout = readtable(filename, opts);
    fileout = table2array(fileout);    

end