function save_artist_4Garrett(Set,Par)

% First we check we check the min/max
baseFolder_TXT = fullfile('..','Turing',Set.FolderEntete_artists,'TXT folder');
baseFolder_PNG = fullfile('..','Turing',Set.FolderEntete_artists,'PNG folder');
filePattern_TXT = sprintf('%s-it*.txt', Set.FolderEntete_artists);
fileList = dir(fullfile(baseFolder_TXT, filePattern_TXT));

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
    day_index = 1;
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

    axis(ax,'off')
    set(ax,'Position',[0 0 1 1])   % remove margins
    set(fig,'Color','none')        % transparent background
    
    filename_png = sprintf('%s-it%d.png', Set.FolderEntete_artists, name_number);
    %filename_LSA = sprintf('LSA_%s-it%d.txt', Set.FolderEntete_artists, name_number);
    %exportgraphics(fig, fullfile(baseFolder_PNG, filename_png), 'Resolution',300,'BackgroundColor','current');
    frame = getframe(fig);
    imwrite(frame.cdata, fullfile(baseFolder_PNG, filename_png));
    close(fig);
    %LSA_TuringModes_Rectangle(Par, max(X(:,1)), max(X(:,2)), fullfile(baseFolder_LSA, filename_LSA))

    disp(strcat('Saved successful for: ',fileList(it_save).name))
end