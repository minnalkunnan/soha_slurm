function WriteVTKM(FolderResult,X,T,U,name)
    % T = elemental connectivity
    % VTKfid = id of the VTK file
    % X = nodal coordinates

    % Ouvrir
    if ~exist(FolderResult,'dir')
        mkdir(FolderResult);
    end
    FileName = fullfile(FolderResult, strcat(name, '.vtk'));
    
    VTKfid = fopen(FileName,'w');
    if VTKfid == -1
        error('WriteVTKM:FileOpenFailed', 'Unable to open VTK file for writing: %s', FileName);
    end
   
    npoints=size(X,1);              % number of nodes 
    nnodes=3; %size(T,2);           % number of nodes in an element
    ncells=size(T,1);               % number of elements

    % The interlude
    fprintf(VTKfid,'# vtk DataFile Version 3.98\n');
    fprintf(VTKfid,'CNS_Direct_vtk\n');
    fprintf(VTKfid,'ASCII\n');
   
    % Write coordinates
    fprintf(VTKfid,'DATASET UNSTRUCTURED_GRID\n');
    fprintf(VTKfid,'POINTS %i float\n',npoints);
    for n=1:npoints
        fprintf(VTKfid,'%e %e %e\n',[X(n,:) 0]);
    end

    % Write connectivity
    fprintf(VTKfid,'CELLS %i %i\n',ncells,ncells*(nnodes+1));
    for e=1:ncells
        fprintf(VTKfid,'%i ',nnodes,T(e,1)-1);
        fprintf(VTKfid,'%i ',T(e,2)-1);
        fprintf(VTKfid,'%i ',T(e,3)-1);
        fprintf(VTKfid,'\n');
    end
    
    % Write type of element
    type=5;
    fprintf(VTKfid,'CELL_TYPES %i\n',ncells);
    for e=1:ncells
        fprintf(VTKfid,'%i\n',type);
    end

    if length(U)==length(X)
        % Write the values of u
        fprintf(VTKfid,'POINT_DATA %i\n',npoints);
        if size(U,2)==3
            fprintf(VTKfid,'FIELD FieldData 3\n');
        else
          fprintf(VTKfid,'FIELD FieldData 2\n');
        end
        fprintf(VTKfid,'u 1 %i double\n',npoints);
        for n=1:npoints
            fprintf(VTKfid,'%e\n',U(n,1));
        end
    
        % Write the values of v
        fprintf(VTKfid,'v 1 %i double\n',npoints);
        for n=1:npoints
            fprintf(VTKfid,'%e\n',U(n,2));
        end
    
        if size(U,2)==3
            % Write the values of v
            fprintf(VTKfid,'w 1 %i double\n',npoints);
            for n=1:npoints
                fprintf(VTKfid,'%e\n',sqrt(U(n,1)*U(n,1)+U(n,2)*U(n,2)));
            end
        end

    elseif length(U)==length(T)
        fprintf(VTKfid,'CELL_DATA %i\n',ncells);
        fprintf(VTKfid,'FIELD FieldData 1\n');
        fprintf(VTKfid,'gamma 1 %i double\n',ncells);
        for n=1:ncells
            fprintf(VTKfid,'%e\n',U(n,1));
        end
    end
    fclose(VTKfid);

end
