function showFigs(dataT, t_vec, mySystem, studySystem, Y0)
    % This function creates comparison figures for the full model fitting.
    % Input:
    %   dataT - matrix of all data.
    %   t_vec - time vector.
    %   mySystsem - fullSQIRED object for this replication.
    %   studySystem - fullSQIRED object for the study.
    %   Y0 - Initial falues

    %% Construct model
    myF = @(t,Y) mySystem.model(t, Y);
    studyF = @(t,Y) studySystem.model(t, Y);

    %% Solve system using RK4
    [myT, myY] = rk4Systems(myF, 1, 60, Y0, 0.001);
    [studyT, studyY] = rk4Systems(studyF, 1, 60, Y0, 0.001);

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

    %% Plot recovered persons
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

    %% Plot deaths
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

    %% Plot trajectories for S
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

    %% Plot trajectories for Q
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

    %% Plot trajectories for E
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

    %% Compute regression metrics
    % Extract integer days 1:60 from RK4 output
    idxMy    = ismember(round(myT, 5), 1:60);
    idxStudy = ismember(round(studyT, 5), 1:60);

    % Active Infected (AC)
    fitMetrics('Infected (AC) - Replicated Params', dataT{:, "AC"}, myY(idxMy, 3));
    fitMetrics('Infected (AC) - Study Params',      dataT{:, "AC"}, studyY(idxStudy, 3));
    fprintf('--------------------------------------------------------------------------------\n');

    % Recovered (R)
    fitMetrics('Recovered (R) - Replicated Params', dataT{:, "R"},  myY(idxMy, 4));
    fitMetrics('Recovered (R) - Study Params',      dataT{:, "R"},  studyY(idxStudy, 4));
    fprintf('--------------------------------------------------------------------------------\n');

    % Deaths (D)
    fitMetrics('Deaths (D)    - Replicated Params', dataT{:, "D"},  myY(idxMy, 6));
    fitMetrics('Deaths (D)    - Study Params',      dataT{:, "D"},  studyY(idxStudy, 6));

end