%%%%%%%%%%%%%%%%%%%%%
%% D0  First Drift %%
%%%%%%%%%%%%%%%%%%%%%
run('constants.m')
run('functions.m')
LD = 4;            % drift path length in [m]
E0= 6.6e6;          % initial and final mean energy in [eV]
betaxd = 10;        % average horizontal betatron function in [m]
betayd = 10;        % average vertical betatron function in [m]
rw0 = 10e-3;        % average inner radius of round vacuum chamber in [m]
switch_bane1 =0;
%% IBS& LSC
%-------------------------------% IBS %-----------------------------------%
sigdr0_ibs=0; %sigddrift_ibs(LD, E0/me, enx, betaxd);Energy is so low so forget IBS
% IBS-induced absolute energy spread in [MeV] cumulated through d2
sigEr0_ibs = sigdr0_ibs*E0;
%-------------------------------% LSC %-----------------------------------%
[S_dr0, ZLSCDr0]=SMI.LSCDrift( LD,betaxd, betayd, enx,eny, E0, I0);
% S_dr0 is the S-matrix^2
% ZLSCD0 is the longitudinal impedence 
%%%%%%%%%%%%
%% LINAC0 %%
%%%%%%%%%%%%  
L0 = 2.5;            % Linac1 path length in [m]
Eil0= E0;            % initial mean energy in [eV]
Efl0 = 25e6;          % final mean energy in [eV]
betaxl0= 5;        % average horizontal betatron function in [m]
betayl0 = 5;        % average vertical betatron function in [m]
switch_bane1 =0;
sigmaz0 = c*Q/(5.5*I0);  % buncg length
% rw0 = 10e-3;       % average inner radius of round vacuum chamber in [m]
%% 
%-------------------------------% IBS %-----------------------------------%
sigd_L0 = sqrt(sigd0^2 + sigdr0_ibs^2);  % Uncorrelated energy spread at the entrance of L1
% IBS-induced rms absolute energy spread in [MeV] with Bane's approximation
if switch_bane1 == 1
     sigL0_ibs =IBS.drift (L0,  enx, betaxl0, Eil0/me, Efl0/me,sigmaz0)
elseif switch_bane1 == 0
    sigL0_ibs = 0;
end
%-------------------------------% LSC %-----------------------------------%
[S_L0, ZLSCL0]=SMI.LSCDlinac( L0,betaxl0, betayl0, enx,eny, Eil0,Efl0, I0)
%%
%%%%%%%%%%%%%%%%%%%
%%  D1=Drift  
%%%%%%%%%%%%%%%%%%%
LD1 = 4;            % drift path length in [m]
% Eid0 =Efl0 ;           % initial mean energy in [eV]
% Efd0 = Efl0 ;           % final mean energy in [eV]
betaxd0 = 10;        % average horizontal betatron function in [m]
betayd0 = 10;        % average vertical betatron function in [m]
rw0 = 10e-3;        % average inner radius of round vacuum chamber in [m]
switch_bane1 =1
                                                                % compressed modulation wave number
%%
%-------------------------------% IBS %-----------------------------------%
sigdr1_ibs=IBS.drift(LD1, Efl0/me, enx, betaxd0,sigmaz0);
% IBS-induced absolute energy spread in [MeV] cumulated through d2
sigEdr1_ibs = sigdr1_ibs*Efl0;
%-------------------------------% LSC %-----------------------------------%
[S_dr1, ZLSCDr1]=SMI.LSCDrift( LD1,betaxd0, betayd0, enx,eny, Efl0, I0);
%%
sigd_dr1 = sqrt((sigd0^2 + sigdr0_ibs^2)*E0^2+ (sigdr1_ibs^2+sigL0_ibs^2)*Efl0^2)
%%
%%%%%%%%%%%
%%
%%%%%%%%%%%

%% LINAC1 %%
%%%%%%%%%%%%  
L1 = 2.5;            % Linac1 path length in [m]
Eil1= 25e6;;            % initial mean energy in [eV]
Efl1 = 50e6;          % final mean energy in [eV]
betaxl1= 5;        % average horizontal betatron function in [m]
betayl1 = 5;        % average vertical betatron function in [m]
switch_bane1 =0;
sigmaz1 = c*Q/(5.5*I0);  % buncg length
% rw0 = 10e-3;       % average inner radius of round vacuum chamber in [m]
%% 
%-------------------------------% IBS %-----------------------------------%
sigd_L1 = sigd_dr1;  % Uncorrelated energy spread at the entrance of L1
% IBS-induced rms absolute energy spread in [MeV] with Bane's approximation
if switch_bane1 == 1
     sigL1_ibs =IBS.drift (L1,  enx, betaxl1, Eil1/me, Efl1/me,sigmaz1)
elseif switch_bane1 == 0
    sigL1_ibs = 0;
end
%-------------------------------% LSC %-----------------------------------%
[S_L1, ZLSCL1]=SMI.LSCDlinac( L1,betaxl1, betayl1, enx,eny, Eil1,Efl1, I0)
%%
%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%
%%  D2=Drift  
%%%%%%%%%%%%%%%%%%%
LD2 = 10;            % drift path length in [m]
% Eid0 =Efl0 ;           % initial mean energy in [eV]
% Efd0 = Efl0 ;           % final mean energy in [eV]
betaxd0 = 10;        % average horizontal betatron function in [m]
betayd0 = 10;        % average vertical betatron function in [m]
rw0 = 10e-3;        % average inner radius of round vacuum chamber in [m]
switch_bane1 =1
                                                                % compressed modulation wave number
%%
%-------------------------------% IBS %-----------------------------------%
sigdr2_ibs=IBS.drift(LD2, Efl1/me, enx, betaxd0,sigmaz0);
% IBS-induced absolute energy spread in [MeV] cumulated through d2
sigEdr2_ibs = sigdr2_ibs*Efl1;
%-------------------------------% LSC %-----------------------------------%
[S_dr2, ZLSCDr2]=SMI.LSCDrift( LD2,betaxd0, betayd0, enx,eny, Efl1, I0);
%%
sigd_dr2 = sqrt((sigd0^2 + sigdr0_ibs^2)*E0^2+ (sigdr1_ibs^2+sigL0_ibs^2)*Efl0^2 ...
    +(sigdr2_ibs^2+sigL1_ibs^2)*Efl1^2);
%%
%%%%%%%%%%%
%%%%%%%%%%%
%% BC0   
%%%%%%%%%%%
C0 = 10;            % linear compression factor
theta0 = 0.19;     % dipole bending angle in [rad]
Lb0 = 0.5;        % dipole length in [m]
DL0 = 1.0;         % drift length between outer and inner dipole of chicane, in [m]
D012 = 1.5;         % drift length after dipole-2
D013 = DL0;
D014 = D012;
alpha0_in = 3;      % horizontal alpha-function at entrance of chicane
alpha0_w = 0;
beta0_in = 23;      % horizontal betatron function at entrance of chicane, in [m]
beta0_w = 3;        % horizontal betatron function at waist in the second half of chicane, in [m]
%Ef0=Efl0;
R560 = -2*theta0^2*((2/3)*Lb0+DL0);    
%%%%%%%%
%%                                              
k1 = @(lambda) k(lambda)*C0;     % compressed modulation wave number
%% ّIBS &LSC & CSR--------------------------------------------------------%
%-------------------------------% IBS %-----------------------------------%

[sigd_BC0_w, sigdBC0_w_ibs]=IBS.DisSec(sigd_dr2/Efl1,beta0_in, beta0_w, theta0, enx,...
    Efl1/me,  alpha0_in, alpha0_w , DL0,Lb0,  C0, sigmaz0)
%%-------------------------------% LSC %-----------------------------------%
S_BC0 =SMI.LSC_CSRDS(DL0,Lb0,beta0_in,beta0_w, enx, eny, Efl1, I0, theta0, ...
   C0,D012, D013, D014, sigd_BC0_w, k)
%%
close all
%%%%%%%%%%%%%%%%
%% MBI Matrix %%
%%%%%%%%%%%%%%%%
% Transfer matrix from injection to BC0 (included)
M_BC0 = @(lambda) S_BC0(lambda)*S_dr2(lambda)*S_L1(lambda)*S_dr1(lambda)*S_L0(lambda)*S_dr0(lambda);

select = @(M,row,col) M(row,col);
% Gain function after D0+L0+BC0
Gain0 = @(lambda) abs(select(M_BC0(lambda),1,1));

% Energy modulation induced after D0+L0+BC0

Emod0 = @(lambda) abs(select(M_BC0(lambda),2,1));
% Bunching factors (LSC + CSR)
abs_b0 = @(lambda) abs(select(M_BC0(lambda)*bf0(lambda),1,1))*100;

% Energy Modulation 
Emod0_keV = @(lambda) abs(select(M_BC0(lambda)*bf0(lambda),2,1))*Efl1*1e-3;

% Uncorrelated energy spread RMS in induced by LSC in [keV] after BC0
%sigE0_LSC = 1e-3*Efl0*sqrt(2)*sqrt((e0*c/I0)*integral(@(lambda)abs(Emod0(lambda).^2./(lambda.^2)),1e-6,200e-6,'ArrayValued',true));

% Total energy spread after BC0
%sigE0_tot = sqrt((C0^2*sigd_BC0_w^2 + sigdBC0_w_ibs^2)*Efl0^2*1e-6 + sigE0_LSC^2 + switch_lh*C0^2*sigdE_lh^2*1e-6);

%%
fp=1
if fp==1
    f4=figure(14);
    fplot(Emod0_keV,[1e-6,1500e-6],'-r','LineWidth',3,'DisplayName','Exit of BC')
    legend()
    set(gca,'FontSize',16)
    xlabel('\lambda_0 [\mum]','FontSize',16)
    ylabel('\DeltaE_{MBI} [keV]','FontSize',16)
    set(gca,'XTickLabel',{'1','500','1000','1500'})
    
    f5=figure(15);
    fplot(abs_b0,[1e-6,1500e-6],'-r','LineWidth',3, 'DisplayName','Exit of BC')
    set(gca,'FontSize',16)
    xlabel('\lambda_0 [\mum]','FontSize',16)
    ylabel('Bunching factor [%]','FontSize',16)
    set(gca,'XTickLabel',{'1','500','1000','1500'})
    legend()
    %    saveas(f5,['./figures/bunching_',flagLH{switch_lh+1},'_',flagIBS{switch_bane1+1},'_',flagSpreader{switch_spreader+1},'.jpg'])
    
    f6=figure(16);
    fplot(Gain0,[1e-6,1500e-6],'-r','LineWidth',3,'DisplayName','Exit of BC')
    set(gca,'FontSize',16)
    xlabel('\lambda_0 [\mum]','FontSize',16)
    ylabel('Gain','FontSize',16)
    set(gca,'XTickLabel',{'1','500','1000','1500'})
    legend()
end
    

%%
%%%%%%%%%%%%%%
% undulator 

%%%%%%%%%%%%%%%%%%%
%%  D2=Undulator
%%%%%%%%%%%%%%%%%%%
LDu = 1.5;            % drift path length in [m]
% Eid0 =Efl0 ;           % initial mean energy in [eV]
% Efd0 = Efl0 ;           % final mean energy in [eV]
betaxd0 = 10;        % average horizontal betatron function in [m]
betayd0 = 10;        % average vertical betatron function in [m]
rw0 = 10e-3;        % average inner radius of round vacuum chamber in [m]
switch_bane1 =1
  % C0=10                                               % compressed modulation wave number
 I1=C0*I0;
%%
%-------------------------------% IBS %-----------------------------------%
sigun_ibs=IBS.drift(LDu, Efl1/me, enx, betaxd0,sigmaz0);
% IBS-induced absolute energy spread in [MeV] cumulated through d2
sigEun_ibs = sigun_ibs*Efl1;
%-------------------------------% LSC %-----------------------------------%
[S_un, ZLSCun2]=SMI.LSCDrift( LD2,betaxd0, betayd0, enx,eny, Efl1, I1);
%%
%sigd_dr2 = sqrt((sigd0^2 + sigdr0_ibs^2)*E0^2+ (sigdr1_ibs^2+sigL0_ibs^2)*Efl0^2 ...
   % +(sigdr2_ibs^2+sigL1_ibs^2)*Efl1^2);


   %%%%%%%%%%%%%%%%
%% MBI Matrix %%
%%%%%%%%%%%%%%%%
% Transfer matrix from injection to BC0 (included)
M_und = @(lambda) S_un(lambda)*M_BC0(lambda);
select = @(M,row,col) M(row,col);
% Gain function 
Gainund = @(lambda) abs(select(M_und(lambda),1,1));


Emodund = @(lambda) abs(select(M_und(lambda),2,1));
% Bunching factors (LSC + CSR)
abs_b2 = @(lambda) abs(select(M_und(lambda)*bf0(lambda),1,1))*100;

% Energy Modulation 
Emod1_keV = @(lambda) abs(select(M_und(lambda)*bf0(lambda),2,1))*Efl1*1e-3;

% Uncorrelated energy spread RMS in induced by LSC in [keV] after BC0
%sigE1_LSC = 1e-3*Efl0*sqrt(2)*sqrt((e0*c/I0)*integral(@(lambda)abs(Emod0(lambda).^2./(lambda.^2)),1e-6,200e-6,'ArrayValued',true));

% Total energy spread after BC0
%sigE0_tot = sqrt((C0^2*sigd_BC0_w^2 + sigdBC0_w_ibs^2)*Efl0^2*1e-6 + sigE0_LSC^2 + switch_lh*C0^2*sigdE_lh^2*1e-6);

%%

f4=figure(15);
    fplot(Emod1_keV,[1e-6,1500e-6],'-r','LineWidth',3)
    legend()
    set(gca,'FontSize',16)
    xlabel('\lambda_0 [\mum]','FontSize',16)
    ylabel('\DeltaE_{MBI} [keV]','FontSize',16)
    set(gca,'XTickLabel',{'1','500','1000','1500'})

%%

lambda_vec = linspace(10e-6,3000e-6,750);   % your vector
ydata = arrayfun( Emod1_keV, lambda_vec);          % y is numeric, same size as lambda_vec
kmu=2*pi./lambda_vec;
save('spectrum.mat', 'lambda_vec','kmu', 'ydata')
%%
figure
    plot(kmu*10*1e-6,ydata/100,'-r','LineWidth',3)
    legend()
    set(gca,'FontSize',16)
    xlim([0,1])
    xlabel('k_{\mu}[\mu m^{-1}]','FontSize',16)
    ylabel('\Deltap(k_{\mu})','FontSize',16)
    %set(gca,'XTickLabel',{'1','500','1000','1500'})
    %%

A=4;
    n=1; 
    B=1/A;
    p=ydata/100
    Phi_ok=(n*B* sum(p.*kmu))
    sigma_Sp=sum((n*B*(p.*kmu)).^2)/2

    factor=prod(1-(n*B*p).^2/4)


    %%
    clear b1 f1 bf B1 A B
n=[1:8];A=4
    B=@(nv, Av) 1.8 ./(Av .*nv);
    bn= @(nv,Av,Bv) exp(-(nv .*Bv).^2/2) .* besselj(nv, -nv .*Av .*Bv);
    bf_mu = @(Bv, bn, nv) bn * prod( 1 - (nv .* Bv .*p).^2 / 4 );
    factor=@(Bv,nv)prod( 1 - (nv*Bv*p).^2 / 4 );
    sigma_mbi=@(Bv, nv)sum((nv*Bv .*(p .*kmu)).^2) /2;
%figure
%fplot(B,[0.1,3],'-r','LineWidth',3)
%%%%
figure;
%B1=B(n);
%B2=B1/1.8

for i=1 : length(n)
    b1(i)=bn(i, A, B(i,A));
    %b2(i)=bn(i, A, B1(i,A)/1.8);
    B11=B(n(i), A);
    f1(i)=factor(B11,i);
    bf(i)=bf_mu(B11,b1(i),i);
    sigma(i)=sigma_mbi(B(i, A), i);

    %B12=B2(i);
    %f2(i)=factor(B12,1);
    %bf2(i)=bf_mu(B12,b2(i));
    %sigma2(i)=sigma_mbi(B2(i));
end
figure
plot(n,abs(b1),'-r','LineWidth',3)
hold on
%plot(A,abs(b2),':r','LineWidth',3)
%plot(A,f1,'-b','LineWidth',3)
plot(n,abs(bf),'-g','LineWidth',3)
%plot(n,abs(bf2),':g','LineWidth',3)

%%


figure
plot(n,sigma,'-r','LineWidth',3), hold on
%plot(A,sigma2,':r','LineWidth',3)
%%

figure
plot(A,B1,'-r','LineWidth',3)
