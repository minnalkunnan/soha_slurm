function save_postlaunch(species)
close all

png = true;
threshold_activated_cells = 0.5; 

if nargin < 1
    species = 1;
end

folder = uigetdir(fullfile('..', 'Turing'), 'Select the simulation folder');
if folder == 0
    disp('No folder selected. Exiting.');
    return;
end

setFile = fullfile(folder, 'Set.txt');
opts = detectImportOptions(setFile, 'NumHeaderLines', 0);
opts.VariableNamesLine = 1;
opts.DataLine = 2;
Set = table2struct(readtable(setFile, opts));

colormap_name = 'gray';
% species goes from 1 to 4
% enables the user to save with
% 1: A1
% 2: I1
% 3: A2
% 4: I2

% First we check we check the min/max
if species==1
    baseFolder_TXT = fullfile(folder,'TXT folder');
    filePattern_TXT = sprintf('%s-A1-it*.txt', Set.FolderEntete_artists);
    fileList = dir(fullfile(baseFolder_TXT, filePattern_TXT));
    baseFolder_PNG = fullfile(folder,'Binary folder','A1');
    mkdir(baseFolder_PNG);
    %colormap_name = "winter";
elseif species==2
    baseFolder_TXT = fullfile(folder,'TXT folder');
    filePattern_TXT = sprintf('%s-I1-it*.txt', Set.FolderEntete_artists);
    fileList = dir(fullfile(baseFolder_TXT, filePattern_TXT));
    baseFolder_PNG = fullfile('..','Turing',Set.FolderEntete_artists,'PNG folder','I1');
    mkdir(baseFolder_PNG);
    %colormap_name = "summer";
elseif species==3
    baseFolder_TXT = fullfile(folder,'TXT folder');
    filePattern_TXT = sprintf('%s-A2-it*.txt', Set.FolderEntete_artists);
    fileList = dir(fullfile(baseFolder_TXT, filePattern_TXT));
    baseFolder_PNG = fullfile('..','Turing',Set.FolderEntete_artists,'PNG folder','A2');
    mkdir(baseFolder_PNG);
    colormap_name = "sky";
elseif species==4
    baseFolder_TXT = fullfile(folder,'TXT folder');
    filePattern_TXT = sprintf('%s-I2-it*.txt', Set.FolderEntete_artists);
    fileList = dir(fullfile(baseFolder_TXT, filePattern_TXT));
    baseFolder_PNG = fullfile('..','Turing',Set.FolderEntete_artists,'PNG folder','I2');
    mkdir(baseFolder_PNG);
    colormap_name = "hot";
else
    baseFolder_TXT = fullfile(folder,'TXT folder');
    baseFolder_PNG = fullfile('..','Turing',Set.FolderEntete_artists,'PNG folder');
    filePattern_TXT = sprintf('%s-it*.txt', Set.FolderEntete_artists);
    fileList = dir(fullfile(baseFolder_TXT, filePattern_TXT));
    colormap_name = "parula";
end

[~,idx] = sort({fileList.name});
fileList = fileList(idx);
nFiles = length(fileList);

umin = inf; umax = -inf;
xmin = inf; xmax = -inf;
ymin = inf; ymax = -inf;

for it_U = 1:nFiles
    filepath = fullfile(baseFolder_TXT, fileList(it_U).name);
    M = readmatrix(filepath);

    xmin = min(xmin, min(M(:,1))); xmax = max(xmax, max(M(:,1)));
    ymin = min(ymin, min(M(:,2))); ymax = max(ymax, max(M(:,2)));
    umin = min(umin, min(M(:,3))); umax = max(umax, max(M(:,3)));
end

threshold_activated_cells = umax*threshold_activated_cells; 

% Preallocate
node_counts = zeros(nFiles, 1);
time_steps  = zeros(nFiles, 1);

for it_save=1:nFiles
    if png==true
        fileList(it_save).name;
        filepath = fullfile(baseFolder_TXT, fileList(it_save).name);
        M = readmatrix(filepath); 
        X = M(:,1:2);
        U = double(M(:,end) > threshold_activated_cells);
    
        tokens = regexp(fileList(it_save).name, '-it(\d+)\.txt', 'tokens');
        name_number = str2double(tokens{1}{1});
        day_index = 1;                              % Hard coded to be changed if different geometries are used
        T = importfile(strcat('../Mesh/',Set.AnimalName,'/',Set.AnimalName,'Mesh_day',string(day_index),'-Elements.txt'),'e');
    
        width  = xmax - xmin;
        height = ymax - ymin;
        aspect = width / height;
        baseHeight = 500;              % you choose
        baseWidth  = round(baseHeight * aspect);
        fig = figure(... %'Visible','off', ...
                     'Units','pixels', ...
                     'Position',[100 100 baseWidth baseHeight]);
        ax = axes(fig);
        patch(ax,'Faces', T, ...
                  'Vertices', X, ...
                  'FaceVertexCData', U, ...
                  'FaceColor','interp', ...
                  'EdgeColor','none');
                    
        axis(ax,'equal')
        xlim(ax,[xmin xmax])
        ylim(ax,[ymin ymax])
        clim(ax,[umin umax])
        colormap(ax,colormap_name)
    
        axis(ax,'off')
        set(ax,'Position',[0 0 1 1])   % remove margins
        set(fig,'Color','none')        % transparent background
        
        filename_png = sprintf('%s-it%d.tif', Set.FolderEntete_artists, name_number);
        frame = getframe(fig);
        gray_img = rgb2gray(frame.cdata);
        bw = imbinarize(gray_img);
        imwrite(bw, fullfile(baseFolder_PNG, filename_png));
        close(fig);
    
        disp(strcat('Saved successful for: ',fileList(it_save).name))
    end

        fileList(it_save).name;
        filepath = fullfile(baseFolder_TXT, fileList(it_save).name);
        M = readmatrix(filepath); 
        X = M(:,1:2);
        U = M(:,end);
    
        tokens = regexp(fileList(it_save).name, '-it(\d+)\.txt', 'tokens');
        name_number = str2double(tokens{1}{1});
    
        node_counts(it_save) = sum(U > threshold_activated_cells)/size(X,1);
        time_steps(it_save)  = name_number;


       
end

[time_steps, sort_idx] = sort(time_steps);
node_counts = node_counts(sort_idx);

figure;
plot(time_steps, node_counts, '-o', 'LineWidth', 1.5);
xlabel('Time step');
ylabel('Proportion of nodes > threshold');
title(sprintf('Nodes above threshold (%.2f) over time', threshold_activated_cells));
grid on;
saveas(gcf, fullfile(folder, sprintf('nodes_above_threshold_species%d.png', species)));


