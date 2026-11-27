function showFigs(dataT, dailyInfected, t_vec, mySystem, studySystem, Y0)

    myF = @(t,Y) mySystem.model(t, Y);
    studyF = @(t,Y) studySystem.model(t, Y);

    %% Solve system using RK4
    [myT, myY] = rk4Systems(myF, 1, 60, Y0, 0.001);
    [studyT, studyY] = rk4Systems(studyF, 1, 60, Y0, 0.001);

    comparisonFigs(dataT, t_vec, myT, myY, studyT, studyY)
end

function comparisonFigs(dataT, t_vec, myT, myY, studyT, studyY)
    %% Plot infected persons
    figure;
    tiledlayout(2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    nexttile(1, [1 2]);
    p = plot(t_vec, dataT{:, "AC"}, "o", "DisplayName", "Infected Persons");                        % Observed data
    p.MarkerFaceColor = p.Color;
    hold on;
    plot(myT, myY(:, 3), "LineWidth", 2, "DisplayName", "Predicted Infected Trajectory (Replicated Parameters)");   % Predicted with replicated params
    hold on;
    plot(studyT, studyY(:, 3),"--", "LineWidth", 2, "DisplayName", "Predicted Infected Trajectory (Study Parameters)");  % Predicted with study params
    hold on;
    xlabel("t");
    ylabel("Infected People");
    legend("show");
    ylim([0, max(dataT{:,"AC"})*1.2]);
    title("Infected Persons across the Observation Period");
    grid("on");

    nexttile(3, [1 2]);
    q = plot(t_vec, dataT{:, "R"}, "o", "DisplayName", "Recovered Persons");
    q.MarkerFaceColor = q.Color;
    hold on;
    plot(myT, myY(:, 4), "LineWidth", 2, "DisplayName", "Predicted Recovered Trajectory (Replicated Parameters)");   % Predicted with replicated params
    hold on;
    plot(studyT, studyY(:, 4), "--", "LineWidth", 2, "DisplayName", "Predicted Recovered Trajectory (Study Parameters)");  % Predicted with study params
    hold on;
    xlabel("t");
    ylabel("Recovered People");
    legend("show");
    ylim([0, max(dataT{:,"R"})*1.2]);
    title("Recovered Persons across the Observation Period");
    grid("on");

    nexttile(6, [1 2]);
    r = plot(t_vec, dataT{:, "D"}, "o", "DisplayName", "Deaths");
    r.MarkerFaceColor = r.Color;
    hold on;
    plot(myT, myY(:, 6), "LineWidth", 2, "DisplayName", "Predicted Deaths (Replicated Parameters)");   % Predicted with replicated params
    hold on;
    plot(studyT, studyY(:, 6), "--", "LineWidth", 2, "DisplayName", "Predicted Deaths (Study Parameters)");  % Predicted with study params
    hold on;
    xlabel("t");
    ylabel("Deaths");
    legend("show");
    ylim([0, max(dataT{:,"D"})*1.2]);
    title("Deaths across the Observation Period");
    grid("on"); 

    figure;
    tiledlayout(2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    nexttile(1, [1 2]);
    plot(myT, myY(:, 1), "LineWidth", 2, "DisplayName", "Predicted Susceptible People (Replicated Parameters)");
    hold on;
    plot(studyT, studyY(:, 1), "LineWidth", 2, "DisplayName", "Predicted Susceptible People (Study Parameters)");
    hold on;
    xlabel("t");
    ylabel("Susceptible people");
    legend("show");
    % ylim([0, max(dataT{:,"D"})*1.2]);
    title("Susceptible Persons across the Observation Period");
    grid("on"); 

    nexttile(3, [1 2]);
    plot(myT, myY(:, 2), "LineWidth", 2, "DisplayName", "Predicted Quarantined People (Replicated Parameters)");
    hold on;
    plot(studyT, studyY(:, 2), "LineWidth", 2, "DisplayName", "Predicted Quarantined People (Study Parameters)");
    hold on;
    xlabel("t");
    ylabel("Quarantined people");
    legend("show");
    % ylim([0, max(dataT{:,"D"})*1.2]);
    title("Quarantined Persons across the Observation Period");
    grid("on"); 

    nexttile(6, [1 2]);
    plot(myT, myY(:, 5), "LineWidth", 2, "DisplayName", "Predicted Level of Education (Replicated Parameters)");
    hold on;
    plot(studyT, studyY(:, 5), "LineWidth", 2, "DisplayName", "Predicted Level of Education (Study Parameters)");
    hold on;
    xlabel("t");
    ylabel("Education");
    legend("show");
    % ylim([0, max(dataT{:,"D"})*1.2]);
    title("Education Level across the Observation Period");
    grid("on"); 
end