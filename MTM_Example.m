clc, clear, close all
tic
dir_modaldata ='.\Riz_Z+LP_2000modes'; % filepath of modal info 
dir_inp = '.\LoadTimeHistories'; % filepath of dynamic-load time histories
dir_outdata = '.\MTMResults';% filepath of outputs
if ~exist(dir_outdata, 'dir')
    mkdir(dir_outdata);
end

%% load modal period information
file_modal = [dir_modaldata, '\Periods.txt'];
Info_modal = readtable(file_modal);
Tn = Info_modal.Period; % periods
M_norm = 1E-6*Info_modal.ModalMass(1); % Normalized modal mass
ModeNo = size(Info_modal,1);

%% load mode shapes of reponse points with interest,i.e. output state transition matrix
for fl = 1:11 
    file_MSob = [dir_modaldata, '\ModeShapeOb_FL',num2str(fl),'.txt'];
    Info_MSob = readtable(file_MSob); 
    JointID = unique(Info_MSob.Joint,'stable'); 
    Nrsp{fl} = width(Info_MSob)-2; % number of response types for each node
    Joint_Ob{fl} = JointID;
    for i = 1:ModeNo 
       id =  Info_MSob.Mode==i;
       temp = table2array(Info_MSob(id,3:end));
       temp = temp';
       Phi_ob{fl}(:,i)=temp(:);
    end
end

%% get excited DOFs and load amplitudes 
% load mode shapes of excited points,i.e. intput state transition matrix
file_NodeF = [dir_modaldata, '\JointLoad.txt']; % Load Pattern in FEM model, 
                                       % contain information for excited nodes
Info_NodeF = readtable(file_NodeF);
P_dist = zeros(3*length(Info_NodeF.Joint),2); % dim-3Np x 2, nrows=no. of excited nodes x 3(dofs)
                                              % Col.1-IDs of DOFs for excited nodes,
                                              % Col.2-Load amplitudes(user-defined in FEM model)
for i = 1:length(Info_NodeF.Joint)
    P_dist(3*i-2:3*i,1)  = Info_NodeF.Joint(i)*3-2:Info_NodeF.Joint(i)*3;
    P_dist(3*i-2:3*i,2) = (table2array(Info_NodeF(i,3:5)))'*Info_NodeF.SF(i);     
end

% Delete DOFs without excitations to further reduce computatinal cost
id_NotNP = find(P_dist(:,2)); % find indices of excited DOFs
P_dist = P_dist(id_NotNP,:); 

%% load mode shapes of excited points,i.e. intput state transition matrix
file_MSload = [dir_modaldata, '\ModeShape_Load_points.txt'];
Info_MSload = readtable(file_MSload); 
JointID = unique(Info_MSload.Joint,'stable');

MS_loadsALL=zeros(3*numel(JointID),ModeNo+1); % initialize mode shapes of DOFs for all excited nodes
                                              % the last column-IDs of DOFs
for i = 1:ModeNo 
   id =  Info_MSload.Mode==i;
   MSDisp_tr=table2array(Info_MSload(id,[3,4,5]));
   MSDisp_tr = MSDisp_tr';
   MS_loadsALL(:,i) = MSDisp_tr(:); 
end
MS_loadsALL(:,end) = reshape(([3*JointID-2 3*JointID-1 3*JointID])',[],1);

% Form intput state transition matrix with reduced dimensions
ind_load = ismember(MS_loadsALL(:,end),P_dist(:,1)); % find indices of excited DOFs
Phi_load = MS_loadsALL(ind_load,:);

toc
%% Select modes for response calculation, then set modal damping and mass
Mode = 1:ModeNo; % modes used in MTM (user-defined)
Wn = 2*pi./Tn;
[Zeta_r,a] = RL_Damping(1.4,0.1,0.02,0.02,Tn); % Rayleigh Damping
Mr = M_norm*ones(numel(Mode),1); % modal mass

%% Loops for MTM computations and export results
% parfor (id_case = 1:13,12) % use parallel toolbox
% for id_case = 1:13 % 13 loading cases in total for this demo problem
for id_case = 1 % for quick check
    % load dynamic-load time histories
    file_inp = [dir_inp,'\th_',num2str(id_case),'.txt']; % filename of dynamic-load time histories 
    Load_His = readtable(file_inp);
    tt = Load_His.(1);
    pvalue = table2array(Load_His(:,2:end));
    dt = tt(2)-tt(1);
    input = diag(P_dist(:,2))*pvalue';
    
    % calculate modal responses
    Mode_disp = zeros(numel(Mode),numel(tt));
    Mode_accl = zeros(numel(Mode),numel(tt)); % nrows=no. of modes, ncolumns=no. of timesteps
    for i = 1:numel(Mode)
        % modal dynamic loads
        fr = Phi_load(:,Mode(i))'*input;
        % create state-space for dynamic analysis
        As_Modal = [0 1;-Wn(i)^2 -2*Zeta_r(i)*Wn(i)];
        Bs_Modal = [0; 1/Mr(i)];
        Cs_Modal = [1 0;-Wn(i)^2 -2*Zeta_r(i)*Wn(i)];
        Ds_Modal = [0; 1/Mr(i)];
        sys_Modal = ss(As_Modal,Bs_Modal,Cs_Modal,Ds_Modal); 
        % modal dynamic analysis
        Mode_TH = lsim(sys_Modal,fr,tt); 
        Mode_disp(i,:) = Mode_TH(:,1); % modal displacement responses
        Mode_accl(i,:) = Mode_TH(:,2); % modal acceleration responses
    end

    % compute and save physical responses by floors
    for fl = 1:11
    % parfor (fl = 1:11,20) % use parallel toolbox if necessary
        Ob_accl_temp = (Phi_ob{fl}*Mode_accl)'; % nrows=no. of timesteps, ncolumns=no. of DOFs
        Ob_disp_temp = (Phi_ob{fl}*Mode_disp)';
        Ob_disp = zeros(numel(tt),numel(Joint_Ob{fl}),Nrsp{fl}); % nrows=no. of timesteps;
                                                                 % ncolumns=no. of Nodes
                                                          % npages=number of response types for each node
        Ob_accl = zeros(numel(tt),numel(Joint_Ob{fl}),Nrsp{fl});
        
        for i = 1:Nrsp{fl}
            Ob_disp(:,:,i) = Ob_disp_temp(:,i:Nrsp{fl}:end);
            Ob_accl(:,:,i) = Ob_accl_temp(:,i:Nrsp{fl}:end);
        end
        
        % reorder response data by {joints, time steps} x number of results
        Ob_disp = reshape(Ob_disp,numel(tt)*numel(Joint_Ob{fl}),Nrsp{fl});
        Ob_accl = reshape(Ob_accl,numel(tt)*numel(Joint_Ob{fl}),Nrsp{fl});

        % export results to txt files
        TH_Accl =array2table(Ob_accl);
        TH_Disp =array2table(Ob_disp);
        Outfile_disp = fullfile(dir_outdata,['Disp_Case',num2str(id_case),'_FL_',num2str(fl),'.txt']);
        writetable(TH_Disp,Outfile_disp);
        Outfile_accl = fullfile(dir_outdata,['Accl_Case',num2str(id_case),'_FL_',num2str(fl),'.txt']);
        writetable(TH_Accl,Outfile_accl);

    end
end
toc