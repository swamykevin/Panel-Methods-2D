function plotPanelMethodComparison(packageRoot,cfg,geom,cslv,hess)
%PLOTPANELMETHODCOMPARISON Generate common polar and distribution plots.

    [~,caseIndex] = min(abs(cfg.aoaDeg-cfg.cpAoADeg));
    selectedAoA = cfg.aoaDeg(caseIndex);

    colorCSLV = [0.00 0.45 0.74];
    colorHess = [0.85 0.33 0.10];

    polarFigure = figure('Color','w','Name','Panel method comparison');
    polarLayout = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

    nexttile;
    plot(cfg.aoaDeg,cslv.CL,'-o','Color',colorCSLV, ...
        'LineWidth',1.4,'MarkerSize',4,'DisplayName','CS-LVPM pressure');
    hold on;
    plot(cfg.aoaDeg,hess.CL,'-s','Color',colorHess, ...
        'LineWidth',1.4,'MarkerSize',4,'DisplayName','Hess-Smith pressure');
    plot(cfg.aoaDeg,cslv.CL_KJ,'--','Color',colorCSLV, ...
        'LineWidth',1.0,'DisplayName','CS-LVPM Kutta-Joukowski');
    plot(cfg.aoaDeg,hess.CL_KJ,'--','Color',colorHess, ...
        'LineWidth',1.0,'DisplayName','Hess-Smith Kutta-Joukowski');
    xlabel('\alpha [deg]'); ylabel('C_L'); title('Lift');
    legend('Location','best'); grid on; box on;

    nexttile;
    plot(cfg.aoaDeg,cslv.CM,'-o','Color',colorCSLV, ...
        'LineWidth',1.4,'MarkerSize',4,'DisplayName','CS-LVPM');
    hold on;
    plot(cfg.aoaDeg,hess.CM,'-s','Color',colorHess, ...
        'LineWidth',1.4,'MarkerSize',4,'DisplayName','Hess-Smith');
    xlabel('\alpha [deg]'); ylabel('C_{m,c/4}'); title('Pitching moment');
    legend('Location','best'); grid on; box on;

    nexttile;
    plot(cfg.aoaDeg,cslv.CD,'-o','Color',colorCSLV, ...
        'LineWidth',1.4,'MarkerSize',4,'DisplayName','CS-LVPM');
    hold on;
    plot(cfg.aoaDeg,hess.CD,'-s','Color',colorHess, ...
        'LineWidth',1.4,'MarkerSize',4,'DisplayName','Hess-Smith');
    xlabel('\alpha [deg]'); ylabel('C_D');
    title('Numerical inviscid pressure drag');
    legend('Location','best'); grid on; box on;

    nexttile;
    lower = geom.lowerPanels;
    upper = geom.upperPanels;
    plot(geom.XC(lower),cslv.Cp(lower,caseIndex),'-o', ...
        'Color',colorCSLV,'MarkerSize',3,'DisplayName','CS-LVPM lower');
    hold on;
    plot(geom.XC(upper),cslv.Cp(upper,caseIndex),'-o', ...
        'Color',0.65*colorCSLV,'MarkerSize',3,'DisplayName','CS-LVPM upper');
    plot(geom.XC(lower),hess.Cp(lower,caseIndex),'--s', ...
        'Color',colorHess,'MarkerSize',3,'DisplayName','Hess lower');
    plot(geom.XC(upper),hess.Cp(upper,caseIndex),'--s', ...
        'Color',0.65*colorHess,'MarkerSize',3,'DisplayName','Hess upper');
    set(gca,'YDir','reverse');
    xlabel('x/c'); ylabel('C_p');
    title(sprintf('Pressure distribution, \\alpha = %.1f^\\circ',selectedAoA));
    legend('Location','best'); grid on; box on;

    title(polarLayout,sprintf('NACA %s: CS-LVPM versus Hess-Smith', ...
        cfg.nacaCode));

    distributionFigure = figure('Color','w','Name','Singularity distributions');
    tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

    nexttile;
    plot(geom.sPanel/sum(geom.S),cslv.sigma(:,caseIndex),'-', ...
        'Color',colorCSLV,'LineWidth',1.4,'DisplayName','CS-LVPM');
    hold on;
    plot(geom.sPanel/sum(geom.S),hess.sigma(:,caseIndex),'--', ...
        'Color',colorHess,'LineWidth',1.4,'DisplayName','Hess-Smith');
    xlabel('Boundary arclength/perimeter'); ylabel('\sigma/U_\infty');
    title(sprintf('Constant source strengths, \\alpha = %.1f^\\circ',selectedAoA));
    legend('Location','best'); grid on; box on;

    nexttile;
    plot(geom.sNode/sum(geom.S),cslv.gammaNode(:,caseIndex),'-o', ...
        'Color',colorCSLV,'LineWidth',1.4,'MarkerSize',3, ...
        'DisplayName','Linear nodal vortex');
    hold on;
    plot(geom.sNode/sum(geom.S), ...
        hess.gammaGlobal(caseIndex)*ones(geom.nNodes,1),'--', ...
        'Color',colorHess,'LineWidth',1.4, ...
        'DisplayName','Hess-Smith global vortex');
    xlabel('Boundary arclength/perimeter'); ylabel('\gamma/U_\infty');
    title('Bound vortex-sheet strength');
    legend('Location','best'); grid on; box on;

    if cfg.saveResults
        resultsDirectory = fullfile(packageRoot,'results');
        if ~exist(resultsDirectory,'dir')
            mkdir(resultsDirectory);
        end
        exportgraphics(polarFigure, ...
            fullfile(resultsDirectory,'aerodynamic_comparison.png'),'Resolution',180);
        exportgraphics(distributionFigure, ...
            fullfile(resultsDirectory,'singularity_comparison.png'),'Resolution',180);
    end
end
