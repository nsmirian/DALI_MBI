

 %%
i=0;
 for lam=10e-6:10e-6:6000e-6
i=i+1;
     g(i)=Gain0(lam);
 end

 
 figure
 lam=1e-6:1e-6:600e-6
 plot( lam, g)
 
 % lam=1e-6:10e-6:4500e-6
 kmu=2*pi./lam *1e-6;
 figure 
 plot(kmu,g, '-r','LineWidth',3)
 set(gca,'FontSize',16)
    xlabel('k[\mum^{-1}]','FontSize',16)
    xlim([0.01 1])
    ylabel('Bunching factor [%]','FontSize',16)
ax1 = gca;
 ax2 = axes('Position', ax1.Position,...
           'XAxisLocation','top',...
           'YAxisLocation','right',...
           'Color','none',...
           'XLim', ax1.XLim,...
           'YLim', ax1.YLim,...
           'YTick',[],...
           'Box','off');
 xlabel('\lambda[\mum]','FontSize',16)