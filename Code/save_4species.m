function save_4species(Set,species)

if ~isfield(Set, 'OutputRoot') || isempty(Set.OutputRoot)
    Set.OutputRoot = fullfile('..', 'Turing');
end
if ~isfield(Set, 'MeshRoot') || isempty(Set.MeshRoot)
    Set.MeshRoot = fullfile('..', 'Mesh');
end

% species goes from 1 to 4
% enables the user to save with
% 1: A1
% 2: I1
% 3: A2
% 4: I2

% First we check we check the min/max
if species==1
    baseFolder_TXT = fullfile(Set.OutputRoot, Set.FolderEntete_artists,'TXT folder');
    filePattern_TXT = sprintf('%s-A1-it*.txt', Set.FolderEntete_artists);
    fileList = dir(fullfile(baseFolder_TXT, filePattern_TXT));
    baseFolder_PNG = fullfile(Set.OutputRoot, Set.FolderEntete_artists,'PNG folder','A1');
    mkdir(baseFolder_PNG);
    colormap_name = "winter";
elseif species==2
    baseFolder_TXT = fullfile(Set.OutputRoot, Set.FolderEntete_artists,'TXT folder');
    filePattern_TXT = sprintf('%s-I1-it*.txt', Set.FolderEntete_artists);
    fileList = dir(fullfile(baseFolder_TXT, filePattern_TXT));
    baseFolder_PNG = fullfile(Set.OutputRoot, Set.FolderEntete_artists,'PNG folder','I1');
    mkdir(baseFolder_PNG);
    colormap_name = "summer";
elseif species==3
    baseFolder_TXT = fullfile(Set.OutputRoot, Set.FolderEntete_artists,'TXT folder'); 
    filePattern_TXT = sprintf('%s-A2-it*.txt', Set.FolderEntete_artists);
    fileList = dir(fullfile(baseFolder_TXT, filePattern_TXT));
    baseFolder_PNG = fullfile(Set.OutputRoot, Set.FolderEntete_artists,'PNG folder','A2');
    mkdir(baseFolder_PNG);
    colormap_name = "sky";
elseif species==4
    baseFolder_TXT = fullfile(Set.OutputRoot, Set.FolderEntete_artists,'TXT folder'); 
    filePattern_TXT = sprintf('%s-I2-it*.txt', Set.FolderEntete_artists);
    fileList = dir(fullfile(baseFolder_TXT, filePattern_TXT));
    baseFolder_PNG = fullfile(Set.OutputRoot, Set.FolderEntete_artists,'PNG folder','I2');
    mkdir(baseFolder_PNG);
    colormap_name = "hot";
else
    baseFolder_TXT = fullfile(Set.OutputRoot, Set.FolderEntete_artists,'TXT folder');
    baseFolder_PNG = fullfile(Set.OutputRoot, Set.FolderEntete_artists,'PNG folder');
    filePattern_TXT = sprintf('%s-it*.txt', Set.FolderEntete_artists);
    fileList = dir(fullfile(baseFolder_TXT, filePattern_TXT));
    colormap_name = "parula";
end

if isempty(fileList)
    warning('save_4species:NoFilesFound', 'No TXT files found for %s in %s.', Set.FolderEntete_artists, baseFolder_TXT);
    return;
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

for it_save=1:nFiles
    fileList(it_save).name;
    filepath = fullfile(baseFolder_TXT, fileList(it_save).name);
    M = readmatrix(filepath); 
    X = M(:,1:2);
    U = M(:,end);

    tokens = regexp(fileList(it_save).name, '-it(\d+)\.txt', 'tokens');
    name_number = str2double(tokens{1}{1});
    day_index = 1;                              % Hard coded to be changed if different geometries are used
    T = importfile(fullfile(Set.MeshRoot, Set.AnimalName, strcat(Set.AnimalName,'Mesh_day',string(day_index),'-Elements.txt')),'e');

    width  = xmax - xmin;
    height = ymax - ymin;
    aspect = width / height;
    baseHeight = 500;              % you choose
    baseWidth  = round(baseHeight * aspect);
    fig = figure(...
                 'Visible','off', ...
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
    set(fig,'Color','white')
    
    filename_png = sprintf('%s-it%d.png', Set.FolderEntete_artists, name_number);
    exportgraphics(ax, fullfile(baseFolder_PNG, filename_png), 'Resolution', 150);
    close(fig);

    disp(strcat('Saved successful for: ',fileList(it_save).name))
end
