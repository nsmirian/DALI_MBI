close all
run('constants.m')
run('functions.m')
sigmaz0 = c*Q/(5.5*I0);  % buncg length
C0=1;
LD = 5;            % drift path length in [m]
E1= 50e6;          % initial and final mean energy in [eV]
betaxd = 8;        % average horizontal betatron function in [m]
betayd = 8;        % average vertical betatron function in [m]
rw0 = 10e-3; 
sigmaz1=sigmaz0/C0% average inner radius of round vacuum chamber in [m]
switch_bane1 =0;
%% IBS& LSC
%% -------------------------------% IBS %-----------------------------------%
sigdr1_ibs=IBS.drift(LD, E1/me, enx, betaxd,sigmaz1 );
% IBS-induced absolute energy spread in [MeV] cumulated through d2
sigEdr1_ibs = sigdr1_ibs*E1
%-------------------------------% LSC %-----------------------------------%
[S_dr1, ZLSCDr1]=SMI.LSCDrift( LD,betaxd, betayd, enx,eny, E1, I0);
% S_dr0 is the S-matrix^2
% ZLSCD0 is the longitudinal impedence 
%%%%%%%%%%%%

%%%%%%%%%%%
%% BC1   
%%%%%%%%%%%
  %%
  C0=1;
C1 = 5.;            % linear compression factor
theta1 = 0.053233;     % dipole bending angle in [rad]
Lb1 = 0.5;        % dipole length in [m]
DL1 = 2;         % drift length between outer and inner dipole of chicane, in [m]
D112 = 1;         % drift length after dipole-2
D113 = DL1;
D114 = D112;
alpha1_in = 3;      % horizontal alpha-function at entrance of chicane
alpha1_w = 0;
beta1_in = 23;      % horizontal betatron function at entrance of chicane, in [m]
beta1_w = 10;
I1=C0*I0;% horizontal betatron function at waist in the second half of chicane, in [m]
%Ef1=Efl1;
R561= -2*theta1^2*((2/3)*Lb1+DL1)    
%%%%%%%%
%%          
k1 = @(lambda) k(lambda)*C0;  
k2 = @(lambda) k1(lambda)*C1;          % compressed modulation wave number

%% -------------------------------% IBS %-----------------------------------%

sigE_DS=sqrt((sigdE)^2+(sigdr1_ibs^2)*E1^2);
%[sigd_BC1_w, sigdBC1_w_ibs]=IBS.DisSec(sigE_DS/E1,beta1_in, beta1_w, theta1, enx,...
%    E1/me,  alpha1_in, alpha1_w , DL1,Lb1,  C1,sigmaz1)
sigd_BC1_w=0.; sigdBC1_w_ibs=0;
%% -------------------------------% LSC %-----------------------------------%
S_BC1 =SMI.LSC_CSRDS(DL1,Lb1,beta1_in,beta1_w, enx, eny, E1, I1, theta1, ...
    C1,D112, D113, D114, sigd_BC1_w, k1)

%%
%%%%%%%%%%%%%%%%
%% MBI Matrix %%
%%%%%%%%%%%%%%%%
switch_csr=1
% Transfer matrix from injection to BC1 (included)
M_BC1 = @(lambda)S_BC1(lambda)*S_dr1(lambda);

select = @(M,row,col) M(row,col);

% Gain function after BC1
Gain1 = @(lambda) abs(select(M_BC1(lambda),1,1));

% Energy modulation induced after BC1
Emod1 = @(lambda) abs(select(M_BC1(lambda),2,1));
% Bunching factors (LSC + CSR)
abs_b1 = @(lambda) abs(select(M_BC1(lambda)*bf0(lambda),1,1))*100;

% Energy Modulation 
Emod1_keV = @(lambda) abs(select(M_BC1(lambda)*bf0(lambda),2,1))*E1*1e-3;
%%
% Uncorrelated energy spread RMS in induced by LSC in [keV] after BC1
%sigE1_LSC = 1e-3*Efl1*sqrt(2)*sqrt((e0*c/I1)*integral(@(lambda)abs(Emod1(lambda).^2./(lambda.^2)),1e-6,200e-6,'ArrayValued',true))

% Total energy spread after BC1
%sigE1_tot = sqrt((C1^2*sigd_BC1_w^2 + sigdBC1_w_ibs^2)*Efl1^2*1e-6 + ...
 %   sigE1_LSC^2 + switch_lh*C0^2*C1^2*sigdE_lh^2*1e-6)
fp=1;
 if fp==1
    f4=figure(4);hold on
    fplot(Emod1_keV,[1e-6,200e-6],'-b','LineWidth',3,'DisplayName','Exit of BC1')
    legend()
    set(gca,'FontSize',16)
    xlabel('\lambda_0 [\mum]','FontSize',16)
    ylabel('\DeltaE_{MBI} [keV]','FontSize',16)
   % set(gca,'XTickLabel',{'50','100','150','200'})
    
    f5=figure(5);hold on
    fplot(abs_b1,[1e-6,200e-6],'-b','LineWidth',3, 'DisplayName','Exit of BC1')
    set(gca,'FontSize',16)
    xlabel('\lambda_0 [\mum]','FontSize',16)
    ylabel('Bunching factor [%]','FontSize',16)
   % set(gca,'XTickLabel',{'50','100','150','200'})
    legend()
%    saveas(f5,['./figures/bunching_',flagLH{switch_lh+1},'_',flagIBS{switch_bane1+1},'_',flagSpreader{switch_spreader+1},'.jpg'])
   
    f6=figure(6);hold on
    fplot(Gain1,[1e-6,200e-6],'-b','LineWidth',3,'DisplayName','Exit of BC1')
    set(gca,'FontSize',16)
    xlabel('\lambda_0 [\mum]','FontSize',16)
    ylabel('Gain','FontSize',16)
   % set(gca,'XTickLabel',{'50','100','150','200'})   
    legend()
 end
%%
 %%%%%%%%%%%%
 %%%%%%%%%%%%
 %%%%%%%%%%%
 %% Drift 2nd

 %% -------------------------------% IBS %-----------------------------------%
 sigmaz2=sigmaz1/C1% average inner radius of round vacuum chamber in [m]
 I2=I1*C1;
 LD2=5
sigdr2_ibs=IBS.drift(LD, E1/me, enx, betaxd,sigmaz2 );
% IBS-induced absolute energy spread in [MeV] cumulated through d2
sigEdr2_ibs = sigdr2_ibs*E1
%-------------------------------% LSC %-----------------------------------%

[S_dr2, ZLSCDr2]=SMI.LSCDrift( LD2,betaxd, betayd, enx,eny, E1, I2);
% 

%%%%%%%%%%%%
%% BC 2nd
C2=1.001;
k3 = @(lambda) k2(lambda)*C2;          % compressed modulation wave number

           % linear compression factor
theta1 = 0.0233;     % dipole bending angle in [rad]
Lb1 = 0.5;        % dipole length in [m]
DL1 = 0.5;         % drift length between outer and inner dipole of chicane, in [m]
D112 = 0.5;         % drift length after dipole-2
D113 = DL1;
D114 = D112;
alpha1_in = 3;      % horizontal alpha-function at entrance of chicane
alpha1_w = 0;
beta1_in = 23;      % horizontal betatron function at entrance of chicane, in [m]
beta1_w = 10;
I1=C1*I1;% horizontal betatron function at waist in the second half of chicane, in [m]
%Ef1=Efl1;

R562= -2*theta1^2*((2/3)*Lb1+DL1)   
%% -------------------------------% IBS %-----------------------------------%

sigE_DS=sqrt((sigdE)^2+(sigdr1_ibs^2+sigdr2_ibs^2+sigdBC1_w_ibs^2+sigd_BC1_w^2)*E1^2);
%[sigd_BC2_w, sigdBC2_w_ibs]=IBS.DisSec(sigE_DS/E1,beta1_in, beta1_w, theta1, enx,...
   % E1/me,  alpha1_in, alpha1_w , DL1,Lb1,  C2,sigmaz2)
   sigd_BC2_w=0.0; sigdBC2_w_ibs=0.0;
%% -------------------------------% LSC %-----------------------------------%
S_BC2 =SMI.LSC_CSRDS(DL1,Lb1,beta1_in,beta1_w, enx, eny, E1, I2, theta1, ...
    C2,D112, D113, D114, sigd_BC2_w, k2)
 %%%%%%%%%%%%%%%%
%% MBI Matrix %%
%%%%%%%%%%%%%%%%
switch_csr=1
% Transfer matrix from injection to BC1 (included)
M_BC2 = @(lambda)S_BC2(lambda)*S_dr2(lambda)*M_BC1(lambda);

select = @(M,row,col) M(row,col);

% Gain function after BC1
Gain2 = @(lambda) abs(select(M_BC2(lambda),1,1));

% Energy modulation induced after BC1
Emod2 = @(lambda) abs(select(M_BC2(lambda),2,1));
% Bunching factors (LSC + CSR)
abs_b2 = @(lambda) abs(select(M_BC2(lambda)*bf0(lambda),1,1))*100;

% Energy Modulation 
Emod2_keV = @(lambda) abs(select(M_BC2(lambda)*bf0(lambda),2,1))*E1*1e-3;
%%
% Uncorrelated energy spread RMS in induced by LSC in [keV] after BC1
%sigE1_LSC = 1e-3*Efl1*sqrt(2)*sqrt((e0*c/I1)*integral(@(lambda)abs(Emod1(lambda).^2./(lambda.^2)),1e-6,200e-6,'ArrayValued',true))

% Total energy spread after BC1
%sigE1_tot = sqrt((C1^2*sigd_BC1_w^2 + sigdBC1_w_ibs^2)*Efl1^2*1e-6 + ...
 %   sigE1_LSC^2 + switch_lh*C0^2*C1^2*sigdE_lh^2*1e-6)
fp=1;
 if fp==1
    f4=figure(4);hold on
    fplot(Emod2_keV,[1e-6,200e-6],'-r','LineWidth',3,'DisplayName','Exit of BC2')
    legend()
    set(gca,'FontSize',16)
    xlabel('\lambda_0 [\mum]','FontSize',16)
    ylabel('\DeltaE_{MBI} [keV]','FontSize',16)
   % set(gca,'XTickLabel',{'50','100','150','200'})
    
    f5=figure(5);hold on
    fplot(abs_b2,[1e-6,200e-6],'-r','LineWidth',3, 'DisplayName','Exit of BC2')
    set(gca,'FontSize',16)
    xlabel('\lambda_0 [\mum]','FontSize',16)
    ylabel('Bunching factor [%]','FontSize',16)
   % set(gca,'XTickLabel',{'50','100','150','200'})
    legend()
%    saveas(f5,['./figures/bunching_',flagLH{switch_lh+1},'_',flagIBS{switch_bane1+1},'_',flagSpreader{switch_spreader+1},'.jpg'])
   
    f6=figure(6);hold on
    fplot(Gain2,[1e-6,200e-6],'-r','LineWidth',3,'DisplayName','Exit of BC2')
    set(gca,'FontSize',16)
    xlabel('\lambda_0 [\mum]','FontSize',16)
    ylabel('  ','FontSize',16)
   % set(gca,'XTickLabel',{'50','100','150','200'})   
    legend()
 end
