function [X,U]=Turing_function_Sch_neighboor_conv(Par,Set)

%% I-1 Definition of some internal parameters

Set.du0=0;        %double(du0);
Set.dv0=0;        %double(dv0);
Set.varCI=1; 
Set.sensCI=1;   %1 = +
                %0 = -
Par.Du=1; 
Set.tol=1e-6;
Set.kmax=80;
Par.nl=1;
Set.tend=10;

% Plotting parameters for output
Set.PlotIter=1;         % 0 No output.
                        % =1 One line/increment.
                        % =2 All iterations/increment
Set.nTimesPlot=10;      % Number of outputs for spatal plots

%% I-2 Creation of the Mesh
% Creation of two matrix :
%
% * $X$ : Coordinates of the nodes
% * $T$ : Connectivity of the elements

[T, X, Set] = MeshExtract(Set);

%% I-3 Implementation of the Initial conditions
% Creation of a vector $y_0$ with the initial condition in the following form :
%
% $$ y_0 = [u_1(t=0), ..., u_{nx}(t=0), v_1(t=0), ..., v_{nx}(t=0)] $$ 

% If we want to have the same random:
rng('default');
rng(2);

y0_save=0;
if Set.IC==3                                                    % Random value around Set.varCI% around the Set.du0 and Set.dv0
    if Set.growth==1 && Set.growth_it>0                                                     
        [U0,V0,y0] = SpecialIC(T,X,Set);
    else
        rng(2);
        y1=zeros(size(X,1),1);
        y2=zeros(size(X,1),1);
        activated_idx = randperm(size(X,1), Set.N_points);
        y1(activated_idx) = 2;%Par.VA/2;
        y0=[y1;y2];
    end
elseif Set.IC==2
        xmin = min(X(:,1));  xmax = max(X(:,1));
        ymin = min(X(:,2));  ymax = max(X(:,2));
        gx = xmin : Set.N_points : xmax;
        gy = ymin : Set.N_points : ymax;
        [GX, GY] = meshgrid(gx, gy);
        gridPts = [GX(:), GY(:)];

        activated_idx = unique(dsearchn(X, gridPts));

        y1=zeros(size(X,1),1);
        y2=zeros(size(X,1),1);
        y1(activated_idx) = Par.VA;
        y0=[y1;y2];
elseif Set.IC==1
        rng(1);
        y1=zeros(size(X,1),1);
        y2=zeros(size(X,1),1);
        y1 = Set.N_points*rand(size(X,1), 1);
        y0=[y1;y2];
end

%% I-4 Creation of the Degree of Freedom and Application of the BC
% For each nodes there is two dof : $u$ and $v$.
dof=SetDof(X,Set);
WriteVTKM_4species(Set.Foldername,X,T,[y0(1:Set.nbnodes) y0(Set.nbnodes+1:end)],strcat(Set.FileVTKEntete,'1'))
filename_A1 = strcat(Set.FolderEntete_artists,'-A1-it', string((Set.growthweek-1)*Set.tgrowth+1));    
filename_I1 = strcat(Set.FolderEntete_artists,'-I1-it', string((Set.growthweek-1)*Set.tgrowth+1));  
txtFolder = fullfile(Set.OutputRoot, char(Set.FolderEntete_artists), 'TXT folder');
mkdir(txtFolder);
writematrix([X y0(1:Set.nbnodes)], fullfile(txtFolder, strcat(filename_A1, '.txt')));
writematrix([X y0(Set.nbnodes+1:end)], fullfile(txtFolder, strcat(filename_I1, '.txt')));

%% I-5 Creation of the Matrix K, M and R
%
fprintf('Building system matrices\n')
Xa=zeros(length(X),2);
Set.it_t=0;
[M,K,Ma,R]=FEM_2D(Par,Set,T,X,Xa);

%% I-6 Solve System for all time-steps with mid-point rule
fprintf('Solving all time-steps\n')
[U,V]=Solve(dof,M,Ma,K,R,y0,Par,Set,T,X);
%save test.mat

%% I-8 Saving of the all the variables
save(fullfile(Set.Foldername, 'Turing.mat'),'U','V','Set','Par')
%save test.mat

%% II - FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%

%% II-1 Assembly and construction of the Mass, Rigidity and R matrix from the FEM
%
% *Parameters :*
%
% # Par (struct) : parameters of the model
% # Set (struct) : parameters of the simulation
% # T [nbr element x 4] (2D) : connectivity matrix of the quadrangle elements (2D)
% # X [nbr nodes x 1] : matrix of the coordinates of the nodes
%
% *Returns :*
%
% # M [nbr dof x nbr dof] : Mass matrix
% # K [nbr dof x nbr dof] : Rigidity matrix
% # R [nbr dof x nbr dof] : Linear part of the function $f(u,v)$ 
%
% *Methods :*
%       The dof order's is : y = [u0 u1 ... un v0 v1 ...vn]
%
% * Etap 1 :
%         Construction of a generic rigidity matrix and mass matrix for one generic elements
%         (taking in consideration only 1 dof per node)
%
%         NB : Possible because the mesh is regular and rectangular in a
%         rectangular geometry. Therefore, all elements have the same form of elementar matrix.
%
% * Etap 2 :
%         Assemble the matrix K and M for 1 dof (u) per node
% * Etap 3 :
%       Assemble the matrix K and M for 2 dof (v) per node
%       Systems reads:
%       M*dy/dt + K*y = R*y + F(y)

function [M,K,Ma,R]=FEM_2D(Par,Set,T,X,Xa)

    % 1 - Construction of the elementar matrix :  

        ndof=size(X,1);     % Number of nodes (which is the same than the number of dof u)
                            % NB : the DOF in u have the same numbers than the
                            % number of nodes (to have the numbers of the DOF in
                            % v, we have to add ndof)
                            %
        ne=size(T,1);       % Number of elements
        nnod=size(T,2);     % Number of nodes per elements
        
        idof=zeros(nnod*nnod*ne,1);
        jdof=idof;
        vdofk=idof;
        udofk=idof;
        vdofm=idof;
        Z=sparse(ndof,ndof);
        
        K=Z;
        M=K;
        k=0;

    % 2 - Assembly the matrix K and M for the DOF u :
    for e=1:ne                                   % Loop on elements
        te=T(e,:);                               % For each element, we extract it connectivity which is the DOF of u
        
        
        [Keu,Kev,Mea,Me]=KeMe(T,X,Xa,e);
        
        % Assembly on the DOF.
                                                % This is a special case bc the DOF in u correspond at the connectivities.
        for i=1:nnod                            % Algorith to assemble in 2D (loop in 4)
            idof(k+1:k+nnod)=te;                % Delay in i
            jdof(k+1:k+nnod)=te(i);             % Delay in j
    
            vdofk(k+1:k+nnod)=Kev(:,i);          % We position Ke
            udofk(k+1:k+nnod)=Keu(:,i);          % We position Ke
            adofk(k+1:k+nnod)=Mea(:,i);
            vdofm(k+1:k+nnod)=Me(:,i);           % We position Me
            k=k+nnod;                            % We actualise nnod (for us, it is 4)
        end
    end
        
    % Compact the matrix without the 0                            
    Ku= sparse(idof(1:k),jdof(1:k),udofk(1:k),ndof,ndof);   
    Kv= sparse(idof(1:k),jdof(1:k),vdofk(1:k),ndof,ndof);
    Maa=sparse(idof(1:k),jdof(1:k),adofk(1:k),ndof,ndof);
    M=  sparse(idof(1:k),jdof(1:k),vdofm(1:k),ndof,ndof);
        
    % 3 - Assembly the matrix K and M for the DOF u and v :
    % R=Par.nl*[-Par.gamma*M Z
    %                 Z  Z];
    R=Par.nl*[-M Z
              Z  -Par.gammaI*M];
    M=[ M Z
        Z M];

    Ma=[Maa     Z
        Z       Maa];
    
    K=[Par.Da*Ku Z
       Z  Par.Di*Kv];

end

%% II-2 Construction of the Elementary Rigidity Matrix and Mass Matrix for the DOF $u$
%
% *Parameters :*
%
% # Te [1x4] (2D) : nodes of the generic element
% # Xe [2x4] (2D) : coordinates of the generic nodes
%
% *Returns :*
%
% # Ke [4x4] (2D) : Elementary Rigidity Matrix
% # Me [4x4] (2D) : Elementary Mass Matrix
%
% *Method*
%       This decomposition of the global matrix K and M is possible only because our mesh is rectangular and regular and the global geometry is rectangular
%       
% # 1D : Linear Element
% # 2D : Gaussian Element 

function [Keu,Kev,Mea,Me]=KeMe(T,X,Xa,e)                             
    x1=X(T(e,1),1);
    x2=X(T(e,2),1);
    x3=X(T(e,3),1);
    y1=X(T(e,1),2);
    y2=X(T(e,2),2);
    y3=X(T(e,3),2);

    xa1=Xa(T(e,1),1);
    xa2=Xa(T(e,2),1);
    xa3=Xa(T(e,3),1);
    ya1=Xa(T(e,1),2);
    ya2=Xa(T(e,2),2);
    ya3=Xa(T(e,3),2);

    detJ = (x2-x1)*(y3-y1)-(x3-x1)*(y2-y1);
    A = detJ/2;

    du=1;
    dv=1;

    Me = A/12*[2   1   1 ; ...
               1   2   1 ; ...
               1   1   2];

    B = (1/detJ)*[ y2-y3    y3-y1   y1-y2 ;...  %dn1/dx dN2/dx
                   x3-x2    x1-x3   x2-x1];

    
    DivaA = sum(diag(Xa(T(e,: ), : )*B));

    Mea = A/12*DivaA*[2   1   1 ; ...
                      1   2   1 ; ...
                      1   1   2];

    
    Keu = A*du*B'*B;
    Kev = A*dv*B'*B;
end

%% II-4 Creation of the DOF and the application of BC
% Creation of the dof (2 per node (u,v) ) and application of the BC (Newmann or Periodic)
%
% *Parameters : *
%
% # X [(m+1)*(n+1), 2] (2D) : array of the nodes coordinates
% # Set (struct) : parameters of the simulation
%
% * BCp = 1 : periodic BC
% * BCp = 0 : Newmann
%
% *Returns : *
%   dof (Struct) :
%
% # .f : array which go from 1 to 2*(nbr of nodes)
% # .L : null if Newmann
% # .R : null if Newmann 
%
function dof=SetDof(X,Set)
nn=size(X,1);
dof.f=1:2*nn;   % 2 dof per nodes (u,v)

if Set.BCp>0
    % Extract the nodes on the left side and the right side
    dof.L=find(abs(X(:,1)-min(X(:,1)))<eps);    % close to the minimum
    dof.R=find(abs(X(:,1)-max(X(:,1)))<eps);    % close to the maximum
    
    % Extract the dof (u et v) of the nodes extracted previously
    dof.L=[dof.L dof.L+nn];
    dof.R=[dof.R dof.R+nn];

    % Do the same for the top and bottomn (T, B)
    dof.T=find(abs(X(:,2)-max(X(:,2)))<eps);
    dof.B=find(abs(X(:,2)-min(X(:,2)))<eps);
    dof.T=[dof.T dof.T+nn];
    dof.B=[dof.B dof.B+nn];


    % Identifying the nodes in the top and the rigth
    pT=unique(dof.T);
    pR=unique(dof.R);
    p=[pT' pR'];
    dof.f(p)=[];             % Put these nodes empty
    
else
    % For the Neumann Condition no need of extracting the node. We just put the .L and .R empty
    dof.L=[];   
    dof.R=[];   
end
end

%% II-5 Solves the PDEs:
%% II-5-1 Main Function :
% *Parameters :*
%
% #       dof (struct) : .f list of the DOF,
%                        .L CL left,
%                        .R CL right,
% #      M [nbr dof x nbr dof] : mass matrix
% #      K [nbr dof x nbr dof] : rigidity matrix
% #      R [nbr dof x nbr dof] : matrix of the linear part of the function $f$
% #      y0 [nbr dof x 1] : CI
% #      Par, Set : parameters of the model and simulation
%
% *For the construction of F :*
%
% #      T [nbr elemt x 4] (2D) : Table of connectivity
% #      X [nbr de noeud x 2] (2D) : Table of the coordinates of the nodes
%
% *Returns :*
%
% #      U [nbr timestep x nbr de noeud] : solution of the variable u
% #      V [nbr timestep x nbr de noeud] : solution of the variable v
%
% *Methods :*
%
% which semidisretised read, with y=(u,v):
% M*dy/dt + K*y +R*y +F(y)=0
% and after mid-point rule, with y_np=y_{n+1}:
% (M/dt+0.5*K-0.5*R)*y_n =(M/dt-0.5*K+0.5*R)*y_np + F(0.5*y_n+0.5*y_np)
% which is linearised and solved.
%
function [U,V]=Solve(dof,M,Ma,K,R,y0,Par,Set,T,X)
    nt=Set.tend/Set.dt;         % Number of time step
    nn=size(M,1);               % Number of DOF
    txtFolder = fullfile(Set.OutputRoot, char(Set.FolderEntete_artists), 'TXT folder');
    mkdir(txtFolder);
    
    A=M/Set.dt+0.5*Ma+0.5*K-0.5*R;
    B=M/Set.dt-0.5*Ma-0.5*K+0.5*R;
    
    Y=[];
    Y=[Y; y0'];                  % CI
    
    wf=0.5;                     % weight of time integration
    nnu=nn/2;                   % Number of nodes
    
    it_t=2;
    error=0;
    weight_neighboor=0.5;
    Neighboor_matrix=function_Neighboor_matrix(T);
    convergence_marker = 0;

while convergence_marker==0
    
    Set.it_t=it_t;
    if error==0
        Y=[Y; Y(it_t-1,:)]; 
        
        % Add the neighboor on u
        Y_mid=wf*(Y(it_t,:)+Y(it_t-1,:));
        U_mid=Y_mid(1:nnu); 
        if Set.neighboor
            U_mid = U_mid*Neighboor_matrix;
        end
        Y_mid=[U_mid,Y_mid(nnu+1:end)];

        % Reaction as always
        [F,dF]=FdF(Y_mid,Par,Set,T,X,wf);            
        g=(K-R)*Y(it_t-1,:)'-F;                                     % Initial guess with y_n=y_{n-1}
        [~,gb]=BC(A-dF,g,dof);
        k=0;
        while norm(gb)>Set.tol && k<Set.kmax
            k=k+1;
            [Ab,gb]=BC(A-dF,g,dof);
            dY=-Ab\gb;
            Y(it_t,:)=Update(Y(it_t,:),dY,dof);                       % Yi = Yi+dY

            % Update the neighboor too
            Y_mid=wf*(Y(it_t,:)+Y(it_t-1,:));
            U_mid=Y_mid(1:nnu); 
            if Set.neighboor
                U_mid = U_mid*Neighboor_matrix;
            end
            Y_mid=[U_mid,Y_mid(nnu+1:end)];
            
            [F,dF]=FdF(Y_mid,Par,Set,T,X,wf);    % F(Yi+1/2)
            if Set.PlotIter>1
                fprintf('Incr=%i, Iter=%i, |g|=%e, |dY|=%e\n',it_t,k,norm(g),norm(dY));
            end
            g=A*Y(it_t,:)'-B*Y(it_t-1,:)'-F;
        end

        if k>=Set.kmax
            U=Y(:,1:nnu);   
            V=Y(:,nnu+1:end);
            
            WriteVTKM_4species(Set.Foldername,X,T,[U(it_t,:); V(it_t,:)]',strcat(Set.FileVTKEntete,string(it_t)))
            
            filename_A1 = strcat(Set.FolderEntete_artists,'-A1-it', string((Set.growthweek-1)*Set.tgrowth+it_t));    
            filename_I1 = strcat(Set.FolderEntete_artists,'-I1-it', string((Set.growthweek-1)*Set.tgrowth+it_t));  
            writematrix([X U(it_t,:)'], fullfile(txtFolder, strcat(filename_A1, '.txt')));
            writematrix([X V(it_t,:)'], fullfile(txtFolder, strcat(filename_I1, '.txt')));
            
            %y0_save=Y(end,:);
            %save(string(Set.Foldername)+'/y0','y0_save');
            fprintf('Did not converge in increment %i after %i iterations.',it_t,Set.kmax)
            error=1;
        end

        if Set.PlotIter>0
            fprintf('Simu %i - Day %i - Time %i/%i - Iteration for convergence %i \n',Set.simu, Set.growthweek,it_t,Set.tgrowth,k);
        end
    
        if mod(it_t,Set.convergence_save)==0 && it_t>Set.convergence_save+1
            U=Y(:,1:nnu);   
            V=Y(:,nnu+1:end);
           
            WriteVTKM_4species(Set.Foldername,X,T,[U(it_t,:); V(it_t,:)]',strcat(Set.FileVTKEntete,num2str(it_t)))
             
            filename_A1 = strcat(Set.FolderEntete_artists,'-A1-it', string((Set.growthweek-1)*Set.tgrowth+it_t));    
            filename_I1 = strcat(Set.FolderEntete_artists,'-I1-it', string((Set.growthweek-1)*Set.tgrowth+it_t));  
            writematrix([X U(it_t,:)'], fullfile(txtFolder, strcat(filename_A1, '.txt')));
            writematrix([X V(it_t,:)'], fullfile(txtFolder, strcat(filename_I1, '.txt')));

            diff=sum(abs(V(it_t,:)-V(it_t-Set.convergence_interval,:)))+sum(abs(U(it_t,:)-U(it_t-Set.convergence_interval,:)));
            
            fprintf('U-convergence = %e, V-convergence = %e \n',diff/size(X,1));

            if diff/size(X,1)<=Set.convergence_tol && it_t>Set.convergence_begin
                convergence_marker=1;
            end
        end
        it_t=it_t+1;
    
        if it_t>=Set.convergence_max
            convergence_marker=1;
        end

    end
end


%y0_save=Y(end,:);
%save(string(Set.Foldername)+'/y0','y0_save');
disp('y0 saved')
U=Y(:,1:nnu);   
V=Y(:,nnu+1:end);
fin=size(U);
Folder = fileparts(Set.Foldername);
WriteVTKM_4species(Folder,X,T,[U(end,:); V(end,:)]',Set.FolderEntete)

filename_A1 = strcat(Set.FolderEntete_artists,'-A1-it', string((Set.growthweek-1)*Set.tgrowth+it_t));    
filename_I1 = strcat(Set.FolderEntete_artists,'-I1-it', string((Set.growthweek-1)*Set.tgrowth+it_t));  
writematrix([X U(end,:)'], fullfile(txtFolder, strcat(filename_A1, '.txt')));
writematrix([X V(end,:)'], fullfile(txtFolder, strcat(filename_I1, '.txt')));
            

end

%% II-5-2 Update of $Y$ :
function Y=Update(Y,dY,dof)
    Y(dof.f)=Y(dof.f)'+dY;
    Y(dof.R)=Y(dof.L);
    if isfield(dof,'T')
        Y(dof.T)=Y(dof.B);
    end
end

%% II-5-3 Application of the boundary conditions on the matrix $A$ and the vector $g$ :
function [A,g]=BC(A,g,dof)
g(dof.L)=g(dof.L)+g(dof.R);
A(dof.L,:)=A(dof.L,:)+A(dof.R,:);
A(:,dof.L)=A(:,dof.L)+A(:,dof.R);
if isfield(dof,'T')
    g(dof.B)=g(dof.B)+g(dof.T);
    A(dof.B,:)=A(dof.B,:)+A(dof.T,:);
    A(:,dof.B)=A(:,dof.B)+A(:,dof.T);
end
g=g(dof.f);
A=A(dof.f,dof.f);
end

%% II-5-5 Calculus of the Non Linear term of the function $f$ :
function [F,dF]=FdF(y,Par,Set,T,X,wf)
% Return residual and FEM linearisation of term
%
% f(v)=v*(1-v)*(v-alpha) + I
%
% for a discretised form, from nodal solution y=[u0 u1 ... un v0 v1 ...vn].
         
nnod=size(T,2);
nn=length(y)/2;       
f=zeros(nn,1);
fb=zeros(nn,1);
ndof=size(X,1);
ne=size(T,1);

xi=[0.5 0; 0 0.5 ;0.5 0.5];   % Integration points
w=zeros(3,1);
w(:,1)=[1 1 1]/6;               % Weights
ng=size(w,1);
ngj=1; % Only one loop in numerical integration (No tensorial extension)
J=zeros(ng,ngj);
idofK11=zeros(nnod*nnod*ne,1);
jdofK11=idofK11;
vdofK11=idofK11;
idofK12=zeros(nnod*nnod*ne,1);
jdofK12=idofK12;
vdofK12=idofK12;
idofK21=zeros(nnod*nnod*ne,1);
jdofK21=idofK21;
vdofK21=idofK21;
idofK22=zeros(nnod*nnod*ne,1);
jdofK22=idofK11;
vdofK22=idofK11;
Z=sparse(nn,nn);
k11=0;
k12=0;
k21=0;
k22=0;

for e=1:ne

    Xe=X(T(e,:),:);
    for ig=1:ng
        for jg=1:ngj
            dN=[1 0 -1
                0 1 -1];
            JT=dN*Xe;                       % Transpose of Jacobian dx/dxi
            J(ig,jg)=det(JT);               % Same for all elements
        end
    end

    idof=T(e,:);
    ue=y(idof);
    ve=y(nn+idof);
    fe=zeros(nnod,1);
    feb=zeros(nnod,1);

    Ke11=zeros(nnod);
    Ke12=zeros(nnod);
    Ke21=zeros(nnod);
    Ke22=zeros(nnod);
 
    for ig=1:ng
        for jg=1:ngj
            N=[xi(ig,1) xi(ig,2) 1-xi(ig,1)-xi(ig,2)];
            ug=N*ue';
            vg=N*ve';
            for ni=1:nnod   

                % num = np.power(A/Ka,n) + kappa*np.ones(np.shape(A))
                % den = np.power(A/Ka,n) + np.power(I/Ki,m) + (1+kappa)*np.ones(np.shape(A))
                % # A: no diffusion
                % A += (VA * H - gammaA * A) * dt
                % # I still diffuses
                % I += (Di * Li + VI*H - gammaI*I) * dt

                fe(ni)=fe(ni)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)  *( Par.VA*(ug^Par.n)/(1+ug^Par.n+vg^Par.m));
                feb(ni)=feb(ni)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*( Par.VI*(ug^Par.n)/(1+ug^Par.n+vg^Par.m));
                for nj=1:nnod
                    Ke11(ni,nj)=Ke11(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VA*(Par.n*ug^(Par.n-1)*(1+vg^Par.m))/(1+ug^Par.n+vg^Par.m)^2);   %fu
                    Ke12(ni,nj)=Ke12(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(-Par.VA*(ug^Par.n*Par.m*vg^(Par.m-1))/(1+ug^Par.n+vg^Par.m)^2);        %fv
                    Ke21(ni,nj)=Ke21(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(-Par.VI*(ug^Par.n*Par.m*vg^(Par.m-1))/(1+ug^Par.n+vg^Par.m)^2);    %gv
                    Ke22(ni,nj)=Ke22(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VI*(Par.n*ug^(Par.n-1)*(1+vg^Par.m))/(1+ug^Par.n+vg^Par.m)^2);     %gu
                end
            end
        end
    end
        
    f(idof)=f(idof)+fe;
    fb(idof)=fb(idof)+feb;
    
    for ni=1:nnod
        idofK11(k11+1:k11+nnod)=T(e,:);
        jdofK11(k11+1:k11+nnod)=T(e,ni);
        vdofK11(k11+1:k11+nnod)=Ke11(:,ni)*wf;
        k11=k11+nnod;

        idofK12(k12+1:k12+nnod)=T(e,:);
        jdofK12(k12+1:k12+nnod)=T(e,ni);
        vdofK12(k12+1:k12+nnod)=Ke12(:,ni)*wf;
        k12=k12+nnod;

        idofK21(k21+1:k21+nnod)=T(e,:);
        jdofK21(k21+1:k21+nnod)=T(e,ni);
        vdofK21(k21+1:k21+nnod)=Ke21(:,ni)*wf;
        k21=k21+nnod;

        idofK22(k22+1:k22+nnod)=T(e,:);
        jdofK22(k22+1:k22+nnod)=T(e,ni);
        vdofK22(k22+1:k22+nnod)=Ke22(:,ni)*wf;
        k22=k22+nnod;
    end
end

F=[f;fb];
K11=sparse(idofK11,jdofK11,vdofK11,ndof,ndof);
K12=sparse(idofK12,jdofK12,vdofK12,ndof,ndof);
K21=sparse(idofK21,jdofK21,vdofK21,ndof,ndof);
K22=sparse(idofK22,jdofK22,vdofK22,ndof,ndof);
dF=[K11 K12
    K21 K22];
end


function [X, Xa] = MeshExtract_inside(Set,it_t)
    if Set.growth==1
        X = importfile(fullfile(Set.ProjectRoot, 'Continuous-Mesh', Set.FoldernameMesh, strcat(Set.AnimalName,'Mesh_day',string(Set.growthweek),string(it_t),'-Nodes.txt')),'n')*Set.scale;
        if it_t>0
            X_previous = importfile(fullfile(Set.ProjectRoot, 'Continuous-Mesh', Set.FoldernameMesh, strcat(Set.AnimalName,'Mesh_day',string(Set.growthweek),string(it_t-1),'-Nodes.txt')),'n')*Set.scale;
            Xa = Set.factor*(X-X_previous)/Set.dt; % zeros(length(X),2);   
        end
        Set.nbnodes=length(X);
    elseif Set.growth==0
        X = importfile(fullfile(Set.MeshRoot, Set.AnimalName, strcat(Set.AnimalName,'Mesh_day',string(Set.growthweek),'-Nodes.txt')),'n')*Set.scale;
        Xa = zeros(length(X),2);
    end
end


function [T, X, Set] = MeshExtract(Set)
        if Set.growth==1
            X = importfile(fullfile(Set.MeshRoot, Set.AnimalName, strcat(Set.AnimalName,'Mesh_day',string(Set.growthweek),'-Nodes.txt')),'n')*Set.scale;
            T = importfile(fullfile(Set.MeshRoot, Set.AnimalName, strcat(Set.AnimalName,'Mesh_day',string(Set.growthweek),'-Elements.txt')),'e');
            Set.nbnodes=length(X);
        elseif Set.growth==0
            X = importfile(fullfile(Set.MeshRoot, Set.AnimalName, strcat(Set.AnimalName,'Mesh_day',string(Set.growthweek),'-Nodes.txt')),'n')*Set.scale;
            T = importfile(fullfile(Set.MeshRoot, Set.AnimalName, strcat(Set.AnimalName,'Mesh_day',string(Set.growthweek),'-Elements.txt')),'e');
            Set.nbnodes=length(X);
        end
end

    function [U_new,V_new,y0] = SpecialIC(T_new,X_new,Set)
        % Importing previous mesh
        splititi=strsplit(Set.Foldername,'-');
        folder=strjoin(splititi(1:size(splititi,2)-1),'-');
        load(fullfile(strcat(folder,'-',string(Set.previousweek)), 'y0.mat'));
        X_old = importfile(fullfile(Set.ProjectRoot, 'Continuous-Mesh', Set.FoldernameMesh, strcat(Set.AnimalName,"Mesh_day",string(Set.previousweek),string(Set.previoustgrowth),"-Nodes.txt")),'n')*Set.scale;
        T_old = importfile(fullfile(Set.MeshRoot, Set.AnimalName, strcat(Set.AnimalName,"Mesh_day",string(Set.previousweek),"-Elements.txt")),'e');
        y0=y0_save;

        nnu=round(size(y0,1)/2);
        % U_old=y0(1:nnu);
        % V_old=y0(nnu+1:end);
        
        % Initialize Unew with NaNs to indicate points outside the original mesh
        U_new = zeros(length(X_new),1);
        V_new = zeros(length(X_new),1);
        
        % Create and find the nearest triangle
        TR = triangulation(T_old, X_old);
        faceIndex = pointLocation(TR, X_new);
        
        % Check for points outside the original mesh
        outside = isnan(faceIndex);
        
        % Loop over points that are inside the original mesh
        for i = 1:length(faceIndex)
            if ~outside(i)
                % Get the vertices of the nearest triangle
                triVertices = T_old(faceIndex(i), :);
                A = X_old(triVertices(1), :);
                B = X_old(triVertices(2), :);
                C = X_old(triVertices(3), :);
                P = X_new(i, :);
                
                % Compute the vectors
                v0 = B - A;
                v1 = C - A;
                v2 = P - A;
                
                % Compute dot products
                d00 = dot(v0, v0);
                d01 = dot(v0, v1);
                d11 = dot(v1, v1);
                d20 = dot(v2, v0);
                d21 = dot(v2, v1);
                
                % Compute barycentric coordinates
                denom = d00 * d11 - d01 * d01;
                v = (d11 * d20 - d01 * d21) / denom;
                w = (d00 * d21 - d01 * d20) / denom;
                u = 1.0 - v - w;
                
                % Store the barycentric coordinates
                baryCoords = [u, v, w];
                
                % Get the values at the vertices of the triangle
                values_u = y0(triVertices);
                values_v = y0(triVertices + nnu);
                
                % Compute the interpolated value using barycentric coordinates
                U_new(i) = baryCoords * values_u';
                V_new(i) = baryCoords * values_v';
            end
        end
    
        % Handle points outside the original mesh using nearest neighbor projection
        if any(outside)
            % Find the nearest neighbor for points outside the original mesh
            nearestIndices = knnsearch(X_old, X_new(outside, :));
            
            % Assign the values from the nearest neighbors
            U_new(outside) = y0(nearestIndices);
            V_new(outside) = y0(nearestIndices + nnu);
        end
        
        % Combine U_new and V_new into y0
        y0 = [U_new; V_new];
    end


    function N=function_Neighboor_matrix(T)
        ndof = max(T(:));    % total number of nodes
        ne = size(T,1);      % number of elements
        nnod = size(T,2);    % nodes per element
        
        % Initialize sparse neighbor matrix
        N = sparse(ndof, ndof);
        
        % Loop over elements
        for e = 1:ne
            nodes = T(e,:); % nodes of element e
            
            % For all pairs of nodes in this element,
            % mark them as neighbors (except self)
            for i1 = 1:nnod
                for i2 = 1:nnod
                    if i1 ~= i2
                        N(nodes(i1), nodes(i2)) = 1;
                    end
                end
            end
        end

        % Normalize rows to sum to 1 (avoid division by zero)
        row_sums = sum(N, 2);
        row_sums(row_sums == 0) = 1;  % Prevent division by zero
        D_inv = spdiags(1 ./ row_sums, 0, ndof, ndof);
        N = D_inv * N;
    end


end
