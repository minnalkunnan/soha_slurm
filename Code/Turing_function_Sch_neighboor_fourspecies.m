function Turing_function_Sch_neighboor_fourspecies(Par,Set)

%% I-1 Definition of some internal parameters

Set.da1=0;        %double(du0);
Set.da2=0; 
Set.di1=0;        %double(dv0);
Set.di2=0; 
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
rng(1);

y0_save=0;

rng(1);
a1=zeros(size(X,1),1);
a2=zeros(size(X,1),1);
i1=zeros(size(X,1),1);
i2=zeros(size(X,1),1);

activated_idx1 = randperm(size(X,1), Set.N_points);
a1(activated_idx1) = Par.VA1;
activated_idx2 = randperm(size(X,1), Set.N_points);
a2(activated_idx2) = Par.VA2;
y0=[a1;a2;i1;i2];

%% I-4 Creation of the Degree of Freedom and Application of the BC
% For each nodes there is two dof : $u$ and $v$.
dof=SetDof(X,Set);
WriteVTKM_4species(Set.Foldername,X,T,[a1 a2 i1 i2],strcat(Set.FileVTKEntete,'1'))
filename_A1 = strcat(Set.FolderEntete_artists,'-A1-it', string((Set.growthweek-1)*Set.tgrowth+1));    
filename_I1 = strcat(Set.FolderEntete_artists,'-I1-it', string((Set.growthweek-1)*Set.tgrowth+1));
filename_A2 = strcat(Set.FolderEntete_artists,'-A2-it', string((Set.growthweek-1)*Set.tgrowth+1));    
filename_I2 = strcat(Set.FolderEntete_artists,'-I2-it', string((Set.growthweek-1)*Set.tgrowth+1)); 
txtFolder = fullfile(Set.OutputRoot, char(Set.FolderEntete_artists), 'TXT folder');
mkdir(txtFolder);
writematrix([X a1], fullfile(txtFolder, strcat(filename_A1, '.txt')));
writematrix([X i1], fullfile(txtFolder, strcat(filename_I1, '.txt')));
writematrix([X a2], fullfile(txtFolder, strcat(filename_A2, '.txt')));
writematrix([X i2], fullfile(txtFolder, strcat(filename_I2, '.txt')));

%% I-5 Creation of the Matrix K, M and R
%
fprintf('Building system matrices\n')
Set.it_t=0;
[M,K,R]=FEM_2D(Par,T,X);

%% I-6 Solve System for all time-steps with mid-point rule
fprintf('Solving all time-steps\n')
Solve(dof,M,K,R,y0,Par,Set,T,X);
%save test.mat

%% I-8 Saving of the all the variables
% save(string(Set.Foldername)+'/Turing','U','V','Set','Par')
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

function [M,K,R]=FEM_2D(Par,T,X)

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
        udofk=idof;
        udofm=idof;
        Z=sparse(ndof,ndof);
        
        K=Z;
        M=K;
        k=0;

    % 2 - Assembly the matrix K and M for the DOF u :
    for e=1:ne                                   % Loop on elements
        te=T(e,:);                               % For each element, we extract it connectivity which is the DOF of u
        
        
        [Ke,Me]=KeMe(T,X,e);
        
        % Assembly on the DOF.
                                                % This is a special case bc the DOF in u correspond at the connectivities.
        for i=1:nnod                            % Algorith to assemble in 2D (loop in 4)
            idof(k+1:k+nnod)=te;                % Delay in i
            jdof(k+1:k+nnod)=te(i);             % Delay in j
    
            udofk(k+1:k+nnod)=Ke(:,i);          % We position Ke
            udofm(k+1:k+nnod)=Me(:,i);          % We position Me
            k=k+nnod;                           % We actualise nnod (for us, it is 4)
        end
    end
        
    % Compact the matrix without the 0                            
    Ku= sparse(idof(1:k),jdof(1:k),udofk(1:k),ndof,ndof);   
    M=  sparse(idof(1:k),jdof(1:k),udofm(1:k),ndof,ndof);
        
    % 3 - Assembly the matrix K and M for the DOF u and v :   
    R=Par.nl*[-M    Z      Z                 Z       
               Z   -M      Z                 Z
               Z    Z      -Par.gamma1*M     Z
               Z    Z      Z      -Par.gamma2*M];
    
    M=[ M   Z   Z   Z
        Z   M   Z   Z
        Z   Z   M   Z
        Z   Z   Z   M];
    
    K=[Par.Da1*Ku   Z           Z           Z
       Z            Par.Da1*Ku  Z           Z
       Z            Z           Par.Di1*Ku  Z 
       Z            Z           Z           Par.Di2*Ku];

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

function [Ke,Me]=KeMe(T,X,e)                             
    x1=X(T(e,1),1);
    x2=X(T(e,2),1);
    x3=X(T(e,3),1);
    y1=X(T(e,1),2);
    y2=X(T(e,2),2);
    y3=X(T(e,3),2);

    detJ = (x2-x1)*(y3-y1)-(x3-x1)*(y2-y1);
    A = detJ/2;

    Me = A/12*[2   1   1 ; ...
               1   2   1 ; ...
               1   1   2];

    B = (1/detJ)*[ y2-y3    y3-y1   y1-y2 ;...  %dn1/dx dN2/dx
                   x3-x2    x1-x3   x2-x1];
    
    Ke = A*B'*B;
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
dof.f=1:4*nn;   % 4 dof per nodes (u,v)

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
function Solve(dof,M,K,R,y0,Par,Set,T,X)
nt=Set.tend/Set.dt;         % Number of time step
nn=size(M,1);               % Number of DOF
txtFolder = fullfile(Set.OutputRoot, char(Set.FolderEntete_artists), 'TXT folder');
mkdir(txtFolder);

A=M/Set.dt+0.5*K-0.5*R;
B=M/Set.dt-0.5*K+0.5*R;

Y=[];
Y=[Y; y0'];                  % CI

wf=0.5;                     % weight of time integration
nnu=nn/4;                   % Number of nodes

it_t=2;
error=0;
weight_neighboor=0.5;
Neighboor_matrix=function_Neighboor_matrix(T);
convergence_marker = 0;

while convergence_marker==0
    
    Set.it_t=it_t;
    %[M,K,R] = FEM_2D(Par,T,X);

    nt=Set.tend/Set.dt;                 % Number of time step
    nn=size(M,1);                       % Number of DOF
    %A=M/Set.dt+0.5*K-0.5*R;     
    %B=M/Set.dt-0.5*K+0.5*R;   

    if error==0
        Y=[Y; Y(it_t-1,:)]; 
        
        % Taking care of the neighboors
        Y_mid=wf*(Y(it_t,:)+Y(it_t-1,:));        
        a1_mid=Y_mid(1:nnu); 
        a1_mid = a1_mid*Neighboor_matrix;
        a2_mid=Y_mid(nnu+1:nnu*2); 
        a2_mid = a2_mid*Neighboor_matrix;
        Y_mid=[a1_mid,a2_mid,Y_mid(nnu*2+1:end)];

        % Reaction as always
        [F,dF]=FdF(Y_mid,Par,T,X,wf);            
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
            a1_mid=Y_mid(1:nnu); 
            a1_mid=a1_mid*Neighboor_matrix;
            a2_mid=Y_mid(nnu+1:2*nnu); 
            a2_mid=a2_mid*Neighboor_matrix;
            Y_mid=[a1_mid,a2_mid,Y_mid(2*nnu+1:end)];
            
            [F,dF]=FdF(Y_mid,Par,T,X,wf);    % F(Yi+1/2)
            if Set.PlotIter>1
                fprintf('Incr=%i, Iter=%i, |g|=%e, |dY|=%e\n',it_t,k,norm(g),norm(dY));
            end
            g=A*Y(it_t,:)'-B*Y(it_t-1,:)'-F;
        end
        
        if k>=Set.kmax
            a1=Y(:,1:nnu);   
            a2=Y(:,nnu+1:2*nnu);
            i1=Y(:,2*nnu+1:3*nnu);   
            i2=Y(:,3*nnu+1:end);

            WriteVTKM_4species(Set.Foldername,X,T,[a1(it_t,:); a2(it_t,:); i1(it_t,:); i2(it_t,:)]',strcat(Set.FileVTKEntete,string(it_t)))
            
            filename_A1 = strcat(Set.FolderEntete_artists,'-A1-it', string((Set.growthweek-1)*Set.tgrowth+it_t));    
            filename_I1 = strcat(Set.FolderEntete_artists,'-I1-it', string((Set.growthweek-1)*Set.tgrowth+it_t)); 
            filename_A2 = strcat(Set.FolderEntete_artists,'-A2-it', string((Set.growthweek-1)*Set.tgrowth+it_t));    
            filename_I2 = strcat(Set.FolderEntete_artists,'-I2-it', string((Set.growthweek-1)*Set.tgrowth+it_t));
            writematrix([X a1(it_t,:)'], fullfile(txtFolder, strcat(filename_A1, '.txt')));
            writematrix([X i1(it_t,:)'], fullfile(txtFolder, strcat(filename_I1, '.txt')));
            writematrix([X a2(it_t,:)'], fullfile(txtFolder, strcat(filename_A2, '.txt')));
            writematrix([X i2(it_t,:)'], fullfile(txtFolder, strcat(filename_I2, '.txt')));

            fprintf('Did not converge in increment %i after %i iterations.',it_t,Set.kmax)
            error=1;
        end
        
        if Set.PlotIter>0
            fprintf('Simu %i - Day %i - Time %i/%i - Iteration for convergence %i \n',Set.simu, Set.growthweek,it_t,Set.tgrowth,k);
        end
    
        if mod(it_t,Set.convergence_save)==0 && it_t>Set.convergence_save+1
            a1=Y(:,1:nnu);   
            a2=Y(:,nnu+1:2*nnu);
            i1=Y(:,2*nnu+1:3*nnu);   
            i2=Y(:,3*nnu+1:end);
           
            WriteVTKM_4species(Set.Foldername,X,T,[a1(it_t,:); a2(it_t,:); i1(it_t,:); i2(it_t,:)]',strcat(Set.FileVTKEntete,string(it_t)))
            
            filename_A1 = strcat(Set.FolderEntete_artists,'-A1-it', string((Set.growthweek-1)*Set.tgrowth+it_t));    
            filename_I1 = strcat(Set.FolderEntete_artists,'-I1-it', string((Set.growthweek-1)*Set.tgrowth+it_t)); 
            filename_A2 = strcat(Set.FolderEntete_artists,'-A2-it', string((Set.growthweek-1)*Set.tgrowth+it_t));    
            filename_I2 = strcat(Set.FolderEntete_artists,'-I2-it', string((Set.growthweek-1)*Set.tgrowth+it_t));
            
            writematrix([X a1(it_t,:)'], fullfile(txtFolder, strcat(filename_A1, '.txt')));
            writematrix([X i1(it_t,:)'], fullfile(txtFolder, strcat(filename_I1, '.txt')));
            writematrix([X a2(it_t,:)'], fullfile(txtFolder, strcat(filename_A2, '.txt')));
            writematrix([X i2(it_t,:)'], fullfile(txtFolder, strcat(filename_I2, '.txt')));            
            
            diff=sum(abs(a1(it_t,:)-a1(it_t-Set.convergence_interval,:)))+sum(abs(a2(it_t,:)-a2(it_t-Set.convergence_interval,:)));
            fprintf('U-convergence = %e, V-convergence = %e \n',diff/size(X,1));

            if diff/size(X,1)<=Set.convergence_tol && it_t>Set.convergence_begin
                convergence_marker=1;
            end
            
        end
        it_t=it_t+1;                    
    end
end


y0_save=Y(end,:);
save(fullfile(Set.Foldername, 'y0.mat'),'y0_save');
disp('y0 saved')

a1=Y(:,1:nnu);   
a2=Y(:,nnu+1:2*nnu);
i1=Y(:,2*nnu+1:3*nnu);   
i2=Y(:,3*nnu+1:end);
Folder = fileparts(Set.Foldername);

WriteVTKM_4species(Folder,X,T,[a1(end,:); a2(end,:); i1(end,:); i2(end,:)]',Set.FolderEntete)
filename_A1 = strcat(Set.FolderEntete_artists,'-A1-it', string((Set.growthweek-1)*Set.tgrowth+it_t));    
filename_I1 = strcat(Set.FolderEntete_artists,'-I1-it', string((Set.growthweek-1)*Set.tgrowth+it_t)); 
filename_A2 = strcat(Set.FolderEntete_artists,'-A2-it', string((Set.growthweek-1)*Set.tgrowth+it_t));    
filename_I2 = strcat(Set.FolderEntete_artists,'-I2-it', string((Set.growthweek-1)*Set.tgrowth+it_t));
writematrix([X a1(end,:)'], fullfile(txtFolder, strcat(filename_A1, '.txt')));
writematrix([X i1(end,:)'], fullfile(txtFolder, strcat(filename_I1, '.txt')));
writematrix([X a2(end,:)'], fullfile(txtFolder, strcat(filename_A2, '.txt')));
writematrix([X i2(end,:)'], fullfile(txtFolder, strcat(filename_I2, '.txt')));            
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
function [F,dF]=FdF(y,Par,T,X,wf)
% Return residual and FEM linearisation of term
%
% f(v)=v*(1-v)*(v-alpha) + I
%
% for a discretised form, from nodal solution y=[u0 u1 ... un v0 v1 ...vn].
         
nnod=size(T,2);
nn=length(y)/4;       
f1=zeros(nn,1);
f2=zeros(nn,1);
f3=zeros(nn,1);
f4=zeros(nn,1);
ndof=size(X,1);
ne=size(T,1);

xi=[0.5 0; 0 0.5 ;0.5 0.5];   % Integration points
w=zeros(3,1);
w(:,1)=[1 1 1]/6;             % Weights
ng=size(w,1);
ngj=1;                        % Only one loop in numerical integration (No tensorial extension)
J=zeros(ng,ngj);
%
idofK11=zeros(nnod*nnod*ne,1);
jdofK11=idofK11;
vdofK11=idofK11;
idofK12=zeros(nnod*nnod*ne,1);
jdofK12=idofK12;
vdofK12=idofK12;
idofK13=zeros(nnod*nnod*ne,1);
jdofK13=idofK13;
vdofK13=idofK13;
idofK14=zeros(nnod*nnod*ne,1);
jdofK14=idofK14;
vdofK14=idofK14;
%
idofK21=zeros(nnod*nnod*ne,1);
jdofK21=idofK21;
vdofK21=idofK21;
idofK22=zeros(nnod*nnod*ne,1);
jdofK22=idofK22;
vdofK22=idofK22;
idofK23=zeros(nnod*nnod*ne,1);
jdofK23=idofK23;
vdofK23=idofK23;
idofK24=zeros(nnod*nnod*ne,1);
jdofK24=idofK24;
vdofK24=idofK24;
%
idofK31=zeros(nnod*nnod*ne,1);
jdofK31=idofK31;
vdofK31=idofK31;
idofK32=zeros(nnod*nnod*ne,1);
jdofK32=idofK32;
vdofK32=idofK32;
idofK33=zeros(nnod*nnod*ne,1);
jdofK33=idofK33;
vdofK33=idofK33;
idofK34=zeros(nnod*nnod*ne,1);
jdofK34=idofK34;
vdofK34=idofK34;
%
idofK41=zeros(nnod*nnod*ne,1);
jdofK41=idofK41;
vdofK41=idofK41;
idofK42=zeros(nnod*nnod*ne,1);
jdofK42=idofK42;
vdofK42=idofK42;
idofK43=zeros(nnod*nnod*ne,1);
jdofK43=idofK43;
vdofK43=idofK43;
idofK44=zeros(nnod*nnod*ne,1);
jdofK44=idofK44;
vdofK44=idofK44;
%
Z=sparse(nn,nn);
k11=0;k12=0;k13=0;k14=0;
k21=0;k22=0;k23=0;k24=0;
k31=0;k32=0;k33=0;k34=0;
k41=0;k42=0;k43=0;k44=0;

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
    a1e=y(idof);
    a2e=y(nn+idof);
    i1e=y(2*nn+idof);
    i2e=y(3*nn+idof);
    
    fe1=zeros(nnod,1);
    fe2=zeros(nnod,1);
    fe3=zeros(nnod,1);
    fe4=zeros(nnod,1);

    Ke11=zeros(nnod);Ke12=zeros(nnod);Ke13=zeros(nnod);Ke14=zeros(nnod);
    Ke21=zeros(nnod);Ke22=zeros(nnod);Ke23=zeros(nnod);Ke24=zeros(nnod);
    Ke31=zeros(nnod);Ke32=zeros(nnod);Ke33=zeros(nnod);Ke34=zeros(nnod);
    Ke41=zeros(nnod);Ke42=zeros(nnod);Ke43=zeros(nnod);Ke44=zeros(nnod);
 
    for ig=1:ng
        for jg=1:ngj
            N=[xi(ig,1) xi(ig,2) 1-xi(ig,1)-xi(ig,2)];
            a1g=N*a1e';
            a2g=N*a2e';
            i1g=N*i1e';
            i2g=N*i2e';
            for ni=1:nnod   
                % # A: no diffusion
                % A += (VA * H - gammaA * A) * dt
                % # I still diffuses
                % I += (Di * Li + VI*H - gammaI*I) * dt

                fe1(ni)=fe1(ni)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*(Par.VA1*Hill_function(a1g,i1g,Par,1));
                fe2(ni)=fe2(ni)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*(Par.VA2*Hill_function(a2g,i2g,Par,2));
                fe3(ni)=fe3(ni)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*(Par.VI11*Hill_function(a1g,i1g,Par,1)+Par.VI12*Hill_function(a2g,i2g,Par,2));
                fe4(ni)=fe4(ni)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*(Par.VI21*Hill_function(a1g,i1g,Par,1)+Par.VI22*Hill_function(a2g,i2g,Par,2));
                
                for nj=1:nnod
                    Ke11(ni,nj)=Ke11(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VA1*Hill_function_a(a1g,i1g,Par,1));     %a1
                    Ke12(ni,nj)=Ke12(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(0);                                          %a2
                    Ke13(ni,nj)=Ke12(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VA1*Hill_function_i(a1g,i1g,Par,1));     %i1   
                    Ke14(ni,nj)=Ke12(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(0);                                          %i2
                    %
                    Ke21(ni,nj)=Ke21(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(0);                                          %a1
                    Ke22(ni,nj)=Ke22(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VA2*Hill_function_a(a2g,i2g,Par,2));     %a2
                    Ke23(ni,nj)=Ke22(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(0);                                          %i1
                    Ke24(ni,nj)=Ke22(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VA2*Hill_function_i(a2g,i2g,Par,2));     %i2
                    %
                    Ke31(ni,nj)=Ke31(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VI11*Hill_function_a(a1g,i1g,Par,1));    %a1
                    Ke32(ni,nj)=Ke32(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VI12*Hill_function_a(a2g,i2g,Par,2));    %a2
                    Ke33(ni,nj)=Ke33(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VI11*Hill_function_i(a1g,i1g,Par,1));    %i1
                    Ke34(ni,nj)=Ke34(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VI12*Hill_function_i(a2g,i2g,Par,2));    %i2
                    %
                    Ke41(ni,nj)=Ke41(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VI21*Hill_function_a(a1g,i1g,Par,1));    %a1
                    Ke42(ni,nj)=Ke42(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VI22*Hill_function_a(a2g,i2g,Par,2));    %a2
                    Ke43(ni,nj)=Ke43(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VI21*Hill_function_i(a1g,i1g,Par,1));    %i1
                    Ke44(ni,nj)=Ke44(ni,nj)+Par.nl*J(ig,jg)*w(ig,jg)*N(ni)*N(nj)*(Par.VI22*Hill_function_i(a2g,i2g,Par,2));    %i2
                end
            end
        end
    end
        
    f1(idof)=f1(idof)+fe1;
    f2(idof)=f2(idof)+fe2;
    f3(idof)=f3(idof)+fe3;
    f4(idof)=f4(idof)+fe4;
    
    for ni=1:nnod
        idofK11(k11+1:k11+nnod)=T(e,:);
        jdofK11(k11+1:k11+nnod)=T(e,ni);
        vdofK11(k11+1:k11+nnod)=Ke11(:,ni)*wf;
        k11=k11+nnod;

        idofK12(k12+1:k12+nnod)=T(e,:);
        jdofK12(k12+1:k12+nnod)=T(e,ni);
        vdofK12(k12+1:k12+nnod)=Ke12(:,ni)*wf;
        k12=k12+nnod;

        idofK13(k13+1:k13+nnod)=T(e,:);
        jdofK13(k13+1:k13+nnod)=T(e,ni);
        vdofK13(k13+1:k13+nnod)=Ke13(:,ni)*wf;
        k13=k13+nnod;

        idofK14(k14+1:k14+nnod)=T(e,:);
        jdofK14(k14+1:k14+nnod)=T(e,ni);
        vdofK14(k14+1:k14+nnod)=Ke14(:,ni)*wf;
        k14=k14+nnod;
        %
        idofK21(k21+1:k21+nnod)=T(e,:);
        jdofK21(k21+1:k21+nnod)=T(e,ni);
        vdofK21(k21+1:k21+nnod)=Ke21(:,ni)*wf;
        k21=k21+nnod;

        idofK22(k22+1:k22+nnod)=T(e,:);
        jdofK22(k22+1:k22+nnod)=T(e,ni);
        vdofK22(k22+1:k22+nnod)=Ke22(:,ni)*wf;
        k22=k22+nnod;
        
        idofK23(k23+1:k23+nnod)=T(e,:);
        jdofK23(k23+1:k23+nnod)=T(e,ni);
        vdofK23(k23+1:k23+nnod)=Ke23(:,ni)*wf;
        k23=k23+nnod;

        idofK24(k24+1:k24+nnod)=T(e,:);
        jdofK24(k24+1:k24+nnod)=T(e,ni);
        vdofK24(k24+1:k24+nnod)=Ke24(:,ni)*wf;
        k24=k24+nnod;
        %
        idofK31(k31+1:k31+nnod)=T(e,:);
        jdofK31(k31+1:k31+nnod)=T(e,ni);
        vdofK31(k31+1:k31+nnod)=Ke31(:,ni)*wf;
        k31=k31+nnod;

        idofK32(k32+1:k32+nnod)=T(e,:);
        jdofK32(k32+1:k32+nnod)=T(e,ni);
        vdofK32(k32+1:k32+nnod)=Ke32(:,ni)*wf;
        k32=k32+nnod;
        
        idofK33(k33+1:k33+nnod)=T(e,:);
        jdofK33(k33+1:k33+nnod)=T(e,ni);
        vdofK33(k33+1:k33+nnod)=Ke33(:,ni)*wf;
        k33=k33+nnod;

        idofK34(k34+1:k34+nnod)=T(e,:);
        jdofK34(k34+1:k34+nnod)=T(e,ni);
        vdofK34(k34+1:k34+nnod)=Ke34(:,ni)*wf;
        k34=k34+nnod;
        %
        idofK41(k41+1:k41+nnod)=T(e,:);
        jdofK41(k41+1:k41+nnod)=T(e,ni);
        vdofK41(k41+1:k41+nnod)=Ke41(:,ni)*wf;
        k41=k41+nnod;

        idofK42(k42+1:k42+nnod)=T(e,:);
        jdofK42(k42+1:k42+nnod)=T(e,ni);
        vdofK42(k42+1:k42+nnod)=Ke42(:,ni)*wf;
        k42=k42+nnod;
        
        idofK43(k43+1:k43+nnod)=T(e,:);
        jdofK43(k43+1:k43+nnod)=T(e,ni);
        vdofK43(k43+1:k43+nnod)=Ke43(:,ni)*wf;
        k43=k43+nnod;

        idofK44(k44+1:k44+nnod)=T(e,:);
        jdofK44(k44+1:k44+nnod)=T(e,ni);
        vdofK44(k44+1:k44+nnod)=Ke44(:,ni)*wf;
        k44=k44+nnod;
        %
    end
end

F=[f1;f2;f3;f4];
K11=sparse(idofK11,jdofK11,vdofK11,ndof,ndof);
K12=sparse(idofK12,jdofK12,vdofK12,ndof,ndof);
K13=sparse(idofK13,jdofK13,vdofK13,ndof,ndof);
K14=sparse(idofK14,jdofK14,vdofK14,ndof,ndof);
%
K21=sparse(idofK21,jdofK21,vdofK21,ndof,ndof);
K22=sparse(idofK22,jdofK22,vdofK22,ndof,ndof);
K23=sparse(idofK23,jdofK23,vdofK23,ndof,ndof);
K24=sparse(idofK24,jdofK24,vdofK24,ndof,ndof);
%
K31=sparse(idofK31,jdofK31,vdofK31,ndof,ndof);
K32=sparse(idofK32,jdofK32,vdofK32,ndof,ndof);
K33=sparse(idofK33,jdofK33,vdofK33,ndof,ndof);
K34=sparse(idofK34,jdofK34,vdofK34,ndof,ndof);
%
K41=sparse(idofK41,jdofK41,vdofK41,ndof,ndof);
K42=sparse(idofK42,jdofK42,vdofK42,ndof,ndof);
K43=sparse(idofK43,jdofK43,vdofK43,ndof,ndof);
K44=sparse(idofK44,jdofK44,vdofK44,ndof,ndof);
%
dF=[K11 K12 K13 K14
    K21 K22 K23 K24
    K31 K32 K33 K34
    K41 K42 K43 K44];
end

function H=Hill_function(a,i,Par,t)
  if t==1
    H=(a^Par.n1)/(1+a^Par.n1+i^Par.m1);
  elseif t==2
    H=(a^Par.n2)/(1+a^Par.n2+i^Par.n2);
  end
end

function H_a=Hill_function_a(a,i,Par,t)
  if t==1
    H_a=(Par.n1*a^(Par.n1-1)*(1+i^Par.m1))/(1+a^Par.n1+i^Par.m1)^2;
  else
    H_a=(Par.n2*a^(Par.n2-1)*(1+i^Par.m2))/(1+a^Par.n2+i^Par.m2)^2;
  end
end

function H_i=Hill_function_i(a,i,Par,t)
    if t==1
        H_i=-(a^Par.n1*Par.m1*i^(Par.m1-1))/(1+a^Par.n1+i^Par.m1)^2;
    else
        H_i=-(a^Par.n2*Par.m2*i^(Par.m2-1))/(1+a^Par.n2+i^Par.m2)^2;
    end
end

function [T, X, Set] = MeshExtract(Set)
    X = importfile(fullfile(Set.MeshRoot, Set.AnimalName, strcat(Set.AnimalName,'Mesh_day',string(Set.growthweek),'-Nodes.txt')),'n')*Set.scale;
    T = importfile(fullfile(Set.MeshRoot, Set.AnimalName, strcat(Set.AnimalName,'Mesh_day',string(Set.growthweek),'-Elements.txt')),'e');
    Set.nbnodes=length(X);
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
