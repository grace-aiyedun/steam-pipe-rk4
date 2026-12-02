classdef MATLAB_PROJECT_APP_2 < matlab.apps.AppBase
    % STEAM TEMPERATURE PROFILE ALONG AN INSULATED STEAM PIPE
    % Author: Abiodun Grace Aiyedun
    %
    % Governing equation (steady-state energy balance on a pipe element):
    %     dT/dx = -K (T - T_inf),   K = h*P/(m_dot*c_p),   P = pi*D
    % Solved numerically with 4th-order Runge-Kutta (RK4) and checked
    % against the exact solution:
    %     T(x) = T_inf + (T_in - T_inf) * exp(-K x)
    %
    % Version 2 improvements:
    %   1. Input checks with friendly error messages (no MATLAB crash)
    %   2. Mid-point temperature is taken exactly at x = L/2
    %   3. Exact (analytical) solution plotted beside RK4, with max error
    %   4. Plot title no longer cut off
    %   5. Unused empty label removed

    % Properties that correspond to app components
    properties (Access = public)
        UIFigure                       matlab.ui.Figure
        ResetButton                    matlab.ui.control.Button
        errorTemp                      matlab.ui.control.Label
        outletTemp                     matlab.ui.control.Label
        midTemp                        matlab.ui.control.Label
        inletTemp                      matlab.ui.control.Label
        ComputeButton                  matlab.ui.control.Button
        NumberofStepsEditField         matlab.ui.control.NumericEditField
        NumberofStepsEditFieldLabel    matlab.ui.control.Label
        hWm2kEditField                 matlab.ui.control.NumericEditField
        CoefficientofHeatTransferWm2KLabel  matlab.ui.control.Label
        SpecificHeatofSteamJkgKEditField  matlab.ui.control.NumericEditField
        SpecificHeatofSteamJkgKEditFieldLabel  matlab.ui.control.Label
        SteamMassFlowratekgsEditField  matlab.ui.control.NumericEditField
        SteamMassFlowratekgsEditFieldLabel  matlab.ui.control.Label
        PipeDiametermEditField         matlab.ui.control.NumericEditField
        PipeDiametermEditFieldLabel    matlab.ui.control.Label
        AmbientTemperatureCEditField   matlab.ui.control.NumericEditField
        AmbientTemperatureCEditFieldLabel  matlab.ui.control.Label
        InletTemperatureCEditField     matlab.ui.control.NumericEditField
        InletTemperatureCEditFieldLabel  matlab.ui.control.Label
        PipeLengthmEditField           matlab.ui.control.NumericEditField
        PipeLengthmEditFieldLabel      matlab.ui.control.Label
        UIAxes                         matlab.ui.control.UIAxes
    end

    % Helper functions
    methods (Access = private)

        function T = rk4Profile(~, x, T_in, T_inf, K)
            % RK4 integration of dT/dx = -K (T - T_inf) on the grid x
            f  = @(Tv) -K * (Tv - T_inf);
            N  = numel(x);
            T  = zeros(1, N);
            T(1) = T_in;
            for n = 1:N-1
                dx = x(n+1) - x(n);
                k1 = dx * f(T(n));
                k2 = dx * f(T(n) + 0.5*k1);
                k3 = dx * f(T(n) + 0.5*k2);
                k4 = dx * f(T(n) +     k3);
                T(n+1) = T(n) + (k1 + 2*k2 + 2*k3 + k4)/6;
            end
        end

        function ok = checkInputs(app, vals, names)
            % Returns false (and shows a message) if any input is missing
            % or physically impossible.
            ok = false;

            % 1. Missing or non-numeric values
            for i = 1:numel(vals)
                v = vals{i};
                if isempty(v) || ~isfinite(v)
                    uialert(app.UIFigure, ...
                        sprintf('Please enter a value for "%s".', names{i}), ...
                        'Missing input');
                    return
                end
            end

            L = vals{1};  D = vals{4};  m_dot = vals{5};
            c_p = vals{6};  h = vals{7};  N = vals{8};

            % 2. Physical limits
            if L <= 0
                msg = 'Pipe length must be greater than 0 m.';
            elseif D <= 0
                msg = 'Pipe diameter must be greater than 0 m.';
            elseif m_dot <= 0
                msg = 'Steam mass flow rate must be greater than 0 kg/s.';
            elseif c_p <= 0
                msg = 'Specific heat of steam must be greater than 0 J/kgK.';
            elseif h < 0
                msg = 'Heat transfer coefficient cannot be negative.';
            elseif N < 2 || N ~= round(N)
                msg = 'Number of steps must be a whole number of at least 2.';
            else
                msg = '';
            end

            if ~isempty(msg)
                uialert(app.UIFigure, msg, 'Invalid input');
                return
            end
            ok = true;
        end
    end

    % Callbacks that handle component events
    methods (Access = private)

        % Button pushed function: ComputeButton
        function ComputeButtonPushed(app, event)
    %--- 1. Read inputs from the UI
    L     = app.PipeLengthmEditField.Value;
    T_in  = app.InletTemperatureCEditField.Value;
    T_inf = app.AmbientTemperatureCEditField.Value;
    D     = app.PipeDiametermEditField.Value;
    m_dot = app.SteamMassFlowratekgsEditField.Value;
    c_p   = app.SpecificHeatofSteamJkgKEditField.Value;
    h     = app.hWm2kEditField.Value;
    N     = app.NumberofStepsEditField.Value;

    %--- 1a. Check inputs before computing
    names = {'Pipe Length', 'Inlet Temperature', 'Ambient Temperature', ...
             'Pipe Diameter', 'Steam Mass Flow rate', ...
             'Specific Heat of Steam', 'Heat Transfer Coefficient', ...
             'Number of Steps'};
    vals  = {L, T_in, T_inf, D, m_dot, c_p, h, N};
    if ~checkInputs(app, vals, names)
        return
    end

    %--- 2. Precompute constants
    P  = pi * D;
    K  = h * P / (m_dot * c_p);
    x  = linspace(0, L, N);

    %--- 3. RK4 integration along the whole pipe
    T = rk4Profile(app, x, T_in, T_inf, K);

    %--- 3a. Exact mid-point: integrate RK4 from 0 to L/2 with the same
    %        step size (rounded so that the last point lands on L/2)
    nMid  = max(1, round((N-1)/2));          % number of steps to L/2
    x_mid = linspace(0, L/2, nMid + 1);
    T_halfway = rk4Profile(app, x_mid, T_in, T_inf, K);
    T_mid = T_halfway(end);

    %--- 3b. Exact (analytical) solution and RK4 error
    x_exact = linspace(0, L, 400);
    T_exact = T_inf + (T_in - T_inf) * exp(-K * x_exact);
    T_exact_nodes = T_inf + (T_in - T_inf) * exp(-K * x);
    maxErr = max(abs(T - T_exact_nodes));

    %--- 4. Plot results
    plot(app.UIAxes, x, T, 'b-', 'LineWidth', 2);
    hold(app.UIAxes, 'on');
    plot(app.UIAxes, x_exact, T_exact, 'k--', 'LineWidth', 1.2);

    % Plot coloured dots: inlet, exact mid-point (x = L/2), outlet
    scatter(app.UIAxes, x(1),   T(1),   50, 'r', 'filled');
    scatter(app.UIAxes, L/2,    T_mid,  50, 'g', 'filled');
    scatter(app.UIAxes, x(end), T(end), 50, 'm', 'filled');

    % Labels, grid, legend
    grid(app.UIAxes, 'on');
    xlabel(app.UIAxes, 'Distance along pipe, x (m)');
    ylabel(app.UIAxes, 'Steam Temperature, T (°C)');
    title(app.UIAxes, {'Steam Temperature Profile', ...
                       'Along Insulated Steam Pipe'});
    legend(app.UIAxes, ...
        'RK4 profile', ...
        'Exact solution', ...
        'Inlet', ...
        'Mid-point (L/2)', ...
        'Outlet', ...
        'Location', 'best');

    hold(app.UIAxes, 'off');

    %--- 5. Update result labels
    app.inletTemp.Text  = sprintf('Inlet Temperature: %.2f °C',      T(1));
    app.midTemp.Text    = sprintf('Mid-point (x = %.3g m) Temperature: %.2f °C', L/2, T_mid);
    app.outletTemp.Text = sprintf('Outlet Temperature: %.2f °C',     T(end));
    app.errorTemp.Text  = sprintf('Max RK4 error vs exact solution: %.2e °C', maxErr);

        end

        % Button pushed function: ResetButton
        function ResetButtonPushed(app, event)
    % 1. Clear input fields
    app.PipeLengthmEditField.Value              = [];
    app.InletTemperatureCEditField.Value        = [];
    app.AmbientTemperatureCEditField.Value      = [];
    app.PipeDiametermEditField.Value            = [];
    app.SteamMassFlowratekgsEditField.Value     = [];
    app.SpecificHeatofSteamJkgKEditField.Value  = [];
    app.hWm2kEditField.Value                    = [];
    app.NumberofStepsEditField.Value            = [];

    % 2. Clear the axes
    cla(app.UIAxes);                            % remove existing plot

    % 2a. Remove legend box
    legend(app.UIAxes, 'off');

    title(app.UIAxes, {'Steam Temperature Profile', ...
                       'Along Insulated Steam Pipe'});
    xlabel(app.UIAxes, 'Distance along pipe, x (m)');
    ylabel(app.UIAxes, 'Steam Temperature, T (°C)');

    % 3. Reset result labels
    app.inletTemp.Text   = '';
    app.midTemp.Text     = '';
    app.outletTemp.Text  = '';
    app.errorTemp.Text   = '';

        end
    end

    % Component initialization
    methods (Access = private)

        % Create UIFigure and components
        function createComponents(app)

            % Create UIFigure and hide until all components are created
            app.UIFigure = uifigure('Visible', 'off');
            app.UIFigure.Position = [100 100 745 400];
            app.UIFigure.Name = 'Steam Pipe Temperature Profile (RK4)';

            % Create UIAxes
            app.UIAxes = uiaxes(app.UIFigure);
            title(app.UIAxes, {'Steam Temperature Profile', 'Along Insulated Steam Pipe'})
            xlabel(app.UIAxes, 'Distance along pipe, x (m)')
            ylabel(app.UIAxes, 'Steam Temperature, T (°C)')
            zlabel(app.UIAxes, 'Z')
            app.UIAxes.Position = [381 131 352 254];

            % Create PipeLengthmEditFieldLabel
            app.PipeLengthmEditFieldLabel = uilabel(app.UIFigure);
            app.PipeLengthmEditFieldLabel.HorizontalAlignment = 'right';
            app.PipeLengthmEditFieldLabel.Position = [9 360 183 22];
            app.PipeLengthmEditFieldLabel.Text = 'Pipe Length (m)';

            % Create PipeLengthmEditField
            app.PipeLengthmEditField = uieditfield(app.UIFigure, 'numeric');
            app.PipeLengthmEditField.AllowEmpty = 'on';
            app.PipeLengthmEditField.Position = [229 360 144 22];
            app.PipeLengthmEditField.Value = [];

            % Create InletTemperatureCEditFieldLabel
            app.InletTemperatureCEditFieldLabel = uilabel(app.UIFigure);
            app.InletTemperatureCEditFieldLabel.HorizontalAlignment = 'right';
            app.InletTemperatureCEditFieldLabel.Position = [6 328 186 22];
            app.InletTemperatureCEditFieldLabel.Text = 'Inlet Temperature (°C)';

            % Create InletTemperatureCEditField
            app.InletTemperatureCEditField = uieditfield(app.UIFigure, 'numeric');
            app.InletTemperatureCEditField.AllowEmpty = 'on';
            app.InletTemperatureCEditField.Position = [229 328 144 22];
            app.InletTemperatureCEditField.Value = [];

            % Create AmbientTemperatureCEditFieldLabel
            app.AmbientTemperatureCEditFieldLabel = uilabel(app.UIFigure);
            app.AmbientTemperatureCEditFieldLabel.HorizontalAlignment = 'right';
            app.AmbientTemperatureCEditFieldLabel.Position = [6 298 186 22];
            app.AmbientTemperatureCEditFieldLabel.Text = 'Ambient Temperature (°C)';

            % Create AmbientTemperatureCEditField
            app.AmbientTemperatureCEditField = uieditfield(app.UIFigure, 'numeric');
            app.AmbientTemperatureCEditField.AllowEmpty = 'on';
            app.AmbientTemperatureCEditField.Position = [229 298 144 22];
            app.AmbientTemperatureCEditField.Value = [];

            % Create PipeDiametermEditFieldLabel
            app.PipeDiametermEditFieldLabel = uilabel(app.UIFigure);
            app.PipeDiametermEditFieldLabel.HorizontalAlignment = 'right';
            app.PipeDiametermEditFieldLabel.Position = [9 264 183 22];
            app.PipeDiametermEditFieldLabel.Text = 'Pipe Diameter (m)';

            % Create PipeDiametermEditField
            app.PipeDiametermEditField = uieditfield(app.UIFigure, 'numeric');
            app.PipeDiametermEditField.AllowEmpty = 'on';
            app.PipeDiametermEditField.Position = [229 264 144 22];
            app.PipeDiametermEditField.Value = [];

            % Create SteamMassFlowratekgsEditFieldLabel
            app.SteamMassFlowratekgsEditFieldLabel = uilabel(app.UIFigure);
            app.SteamMassFlowratekgsEditFieldLabel.HorizontalAlignment = 'right';
            app.SteamMassFlowratekgsEditFieldLabel.Position = [9 230 183 22];
            app.SteamMassFlowratekgsEditFieldLabel.Text = 'Steam Mass Flow rate (kg/s)';

            % Create SteamMassFlowratekgsEditField
            app.SteamMassFlowratekgsEditField = uieditfield(app.UIFigure, 'numeric');
            app.SteamMassFlowratekgsEditField.AllowEmpty = 'on';
            app.SteamMassFlowratekgsEditField.Position = [229 230 144 22];
            app.SteamMassFlowratekgsEditField.Value = [];

            % Create SpecificHeatofSteamJkgKEditFieldLabel
            app.SpecificHeatofSteamJkgKEditFieldLabel = uilabel(app.UIFigure);
            app.SpecificHeatofSteamJkgKEditFieldLabel.HorizontalAlignment = 'right';
            app.SpecificHeatofSteamJkgKEditFieldLabel.Position = [9 200 183 22];
            app.SpecificHeatofSteamJkgKEditFieldLabel.Text = 'Specific Heat of Steam (J/kgK)';

            % Create SpecificHeatofSteamJkgKEditField
            app.SpecificHeatofSteamJkgKEditField = uieditfield(app.UIFigure, 'numeric');
            app.SpecificHeatofSteamJkgKEditField.AllowEmpty = 'on';
            app.SpecificHeatofSteamJkgKEditField.Position = [229 200 144 22];
            app.SpecificHeatofSteamJkgKEditField.Value = [];

            % Create CoefficientofHeatTransferWm2KLabel
            app.CoefficientofHeatTransferWm2KLabel = uilabel(app.UIFigure);
            app.CoefficientofHeatTransferWm2KLabel.HorizontalAlignment = 'right';
            app.CoefficientofHeatTransferWm2KLabel.Position = [-3 164 195 22];
            app.CoefficientofHeatTransferWm2KLabel.Text = 'Heat Transfer Coefficient (W/m^2K)';

            % Create hWm2kEditField
            app.hWm2kEditField = uieditfield(app.UIFigure, 'numeric');
            app.hWm2kEditField.AllowEmpty = 'on';
            app.hWm2kEditField.Position = [229 164 144 22];
            app.hWm2kEditField.Value = [];

            % Create NumberofStepsEditFieldLabel
            app.NumberofStepsEditFieldLabel = uilabel(app.UIFigure);
            app.NumberofStepsEditFieldLabel.HorizontalAlignment = 'right';
            app.NumberofStepsEditFieldLabel.Position = [9 131 183 22];
            app.NumberofStepsEditFieldLabel.Text = 'Number of Steps';

            % Create NumberofStepsEditField
            app.NumberofStepsEditField = uieditfield(app.UIFigure, 'numeric');
            app.NumberofStepsEditField.AllowEmpty = 'on';
            app.NumberofStepsEditField.Position = [229 131 144 22];
            app.NumberofStepsEditField.Value = [];

            % Create ComputeButton
            app.ComputeButton = uibutton(app.UIFigure, 'push');
            app.ComputeButton.ButtonPushedFcn = createCallbackFcn(app, @ComputeButtonPushed, true);
            app.ComputeButton.BackgroundColor = [0 0 1];
            app.ComputeButton.FontColor = [1 1 1];
            app.ComputeButton.Position = [229 96 144 23];
            app.ComputeButton.Text = 'Compute';

            % Create inletTemp
            app.inletTemp = uilabel(app.UIFigure);
            app.inletTemp.Position = [396 100 337 22];
            app.inletTemp.Text = '';

            % Create midTemp
            app.midTemp = uilabel(app.UIFigure);
            app.midTemp.Position = [396 74 337 22];
            app.midTemp.Text = '';

            % Create outletTemp
            app.outletTemp = uilabel(app.UIFigure);
            app.outletTemp.Position = [396 48 337 22];
            app.outletTemp.Text = '';

            % Create errorTemp (RK4 accuracy check)
            app.errorTemp = uilabel(app.UIFigure);
            app.errorTemp.Position = [396 22 337 22];
            app.errorTemp.Text = '';

            % Create ResetButton
            app.ResetButton = uibutton(app.UIFigure, 'push');
            app.ResetButton.ButtonPushedFcn = createCallbackFcn(app, @ResetButtonPushed, true);
            app.ResetButton.BackgroundColor = [0.851 0.3255 0.098];
            app.ResetButton.FontColor = [1 1 1];
            app.ResetButton.Position = [229 57 144 23];
            app.ResetButton.Text = 'Reset';

            % Show the figure after all components are created
            app.UIFigure.Visible = 'on';
        end
    end

    % App creation and deletion
    methods (Access = public)

        % Construct app
        function app = MATLAB_PROJECT_APP_2

            % Create UIFigure and components
            createComponents(app)

            % Register the app with App Designer
            registerApp(app, app.UIFigure)

            if nargout == 0
                clear app
            end
        end

        % Code that executes before app deletion
        function delete(app)

            % Delete UIFigure when app is deleted
            delete(app.UIFigure)
        end
    end
end
