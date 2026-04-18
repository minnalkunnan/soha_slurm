cfg = soha_run_config();
clearvars -except cfg                               % Name of the animal
Set.AnimalName = 'R1-251';
Set.ProjectRoot = cfg.project_root;
Set.CodeRoot = cfg.code_root;
Set.MeshRoot = fullfile(Set.ProjectRoot, 'Mesh');
Set.OutputRoot = fullfile(Set.ProjectRoot, 'Turing');
Set.EnablePNG = cfg.enable_png;

%% 1 - Import data from text file   
DOEplan = [10  4  0.5   5  21  10
           10  4  0.5   5  22  10
           10  4  0.5   5  23  10
           10  4  0.5   5  19  10
           10  4  0.5   5  15 10
           10  4  0.5   5  20 10  
           10  4  0.5   5  25 10
           10  4  0.5   5  30 10
           10  4  0.5   5  35 10 
           10  4  0.5   5  40 10 
           ];

if cfg.smoke_test
    DOEplan = DOEplan(1, :);
end

%% Run the plan - 

for it_para=1:min(cfg.max_experiments, size(DOEplan, 1)) %size(DOEplan,1)%[11 10 25 27 17 14 48]

    % Model :
    Set.Model=0;

    % Parameters fixed by observation (Hill functions)
    Par.n = DOEplan(it_para,1);
    Par.m = DOEplan(it_para,2);
    
    % Free parameters
    Par.VA = DOEplan(it_para,4);        % activator growth rate
    Par.VI = DOEplan(it_para,5);        % inhibitor growth rate
    Par.gammaI = DOEplan(it_para,3);    % inhibitor degradation rate
    Par.Di = DOEplan(it_para,6);                        % inhibitor diffusion coefficient
    Par.Da = 0;

    Set.IC=1;
    Set.N_points = 2;  % 100 - Number of activated points as initial condition
    Set.neighboor = true; 
    
    Set.scale = 100;

    % Growth process
    Set.growth = 0;
    Set.dt=0.01;
    Set.factor=1;

    NbrItTime=[500];
    growthweek=[1];
    Set.tgrowth = NbrItTime(1);
    Set.growth_step=length(growthweek)-1;
    Set.Ly=1*Set.scale;
    Set.Lx=1*Set.scale;

    if cfg.smoke_test
        Set.N_points = min(Set.N_points, 1);
        Set.scale = min(Set.scale, 25);
        Set.dt = 0.05;
        NbrItTime = [25];
        Set.tgrowth = NbrItTime(1);
        Set.Ly = 1 * Set.scale;
        Set.Lx = 1 * Set.scale;
    end

    % Name folder
    Set.simu=it_para;
    Set.FolderEntete=strcat('n-10_m-4_VA-',string(Par.VA),'_VI-',string(Par.VI));
    Set.FolderEntete_artists = Set.FolderEntete;
    Set.FileVTKEntete = strcat(Set.FolderEntete,'_it-');
    Set.FoldernameMesh = strcat(Set.AnimalName,'Mesh-t',string(NbrItTime(1)));

    disp(strcat("Experiment ",string(it_para)," starting and saved in: ",Set.FolderEntete));  
    
    TuringGrow(Par,Set,growthweek,Set.FolderEntete,NbrItTime,cfg);
    if Set.EnablePNG
        save_4species(Set, 1)
        save_4species(Set, 2)
    end
    disp('*********************************************')
end

%% 1 - Function to make it grow

function TuringGrow(Par,Set,growthweek,folderor,NbrItTime,cfg)
    % Boundary Condition :
    Set.BCp=0;      % = 0 : homogeneous Newmann BC,
                    % = 1 : periodic BC

    % Dimension : 
    Set.dim=2;

    % Time Discretisation :
    Set.final=0;
    
    Set.convergence=1;
    Set.convergence_interval=2;
    Set.convergence_begin=49;
    Set.convergence_save=50;
    Set.convergence_max=1000;
    Set.convergence_tol=1e-4;
    
    if cfg.smoke_test
        Set.convergence_interval = 1;
        Set.convergence_begin = 5;
        Set.convergence_save = 5;
        Set.convergence_max = 50;
        Set.convergence_tol = 1e-2;
    end
    
    Set.Foldername = fullfile(Set.OutputRoot, char(Set.FolderEntete));
    mkdir(Set.OutputRoot);
    mkdir(Set.Foldername);
    mkdir(fullfile(Set.Foldername, 'PNG folder'));
    mkdir(fullfile(Set.Foldername, 'TXT folder'));
    writetable(struct2table(Set), fullfile(Set.Foldername, 'Set.txt'))
    writetable(struct2table(Par), fullfile(Set.Foldername, 'Par.txt'))
    
    disp("     Let's begin!")

    for growth_it=0:1:Set.growth_step
        Set.growth_it=growth_it;
        Set.growthweek=growthweek(growth_it+1);
        Set.tgrowth = NbrItTime(growth_it+1);

        if growth_it>0
            Set.previousweek=growthweek(growth_it);
            Set.previoustgrowth= NbrItTime(growth_it);
        end

        Set.Foldername = fullfile(Set.OutputRoot, char(folderor), char(strcat('growth-', string(Set.growthweek))));
        Set.FolderEntete=strcat(folderor,'-Growth-',string(Set.growthweek));        
        Turing_function_Sch_neighboor_conv(Par,Set);
    end

end
