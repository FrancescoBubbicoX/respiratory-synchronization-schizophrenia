function scrollable_ecg_plot(t, ecg_eeg_z, ecg_bp_z, cleanECGchan, Tmax)
    % Parameters
    fs = 1 / mean(diff(t)); % sampling frequency based on time vector
    window_sec = 10;
    total_duration = t(end);         % total duration in seconds
    max_start_time = total_duration - window_sec;

    % Create figure
    hFig = figure('Name', 'Scrollable ECG Viewer', 'NumberTitle', 'off', ...
                  'Position', [100 100 1000 400]);

    % Create axes
    hAx = axes('Parent', hFig, 'Position', [0.07 0.2 0.88 0.7]);

    % Initial indices for plotting
    t0 = 0;
    idx0 = t >= t0 & t < t0 + window_sec;
    h1 = plot(t(idx0), ecg_eeg_z(idx0), 'k', 'LineWidth', 1.2); hold on;
    h2 = plot(t(idx0), ecg_bp_z(idx0),  'r', 'LineWidth', 1.2); hold off;
    xlabel('Time (s)');
    ylabel('Z-scored ECG');
    legend(hAx, cleanECGchan, 'ECG_{biopac}', 'Location', 'best');
    title(hAx, sprintf('Aligned ECG (%.1f - %.1f s)', t0, t0+window_sec));
    grid on;
    xlim(hAx, [t0, t0 + window_sec]);

    % Create a slider with reasonable step size (in time)
    step_size = 2; % seconds to move per tick
    uicontrol('Style', 'slider', ...
              'Min', 0, ...
              'Max', max_start_time, ...
              'Value', 0, ...
              'SliderStep', [step_size / max_start_time, 5 * step_size / max_start_time], ...
              'Units', 'normalized', ...
              'Position', [0.07 0.05 0.88 0.05], ...
              'Callback', @(src,~) updatePlot(get(src,'Value')));

    % Update function
    function updatePlot(start_time)
        % Ensure range stays within signal duration
        stop_time = start_time + window_sec;
        if stop_time > total_duration
            stop_time = total_duration;
            start_time = stop_time - window_sec;
        end

        idx = t >= start_time & t < stop_time;

        set(h1, 'XData', t(idx), 'YData', ecg_eeg_z(idx));
        set(h2, 'XData', t(idx), 'YData', ecg_bp_z(idx));
        xlim(hAx, [start_time, stop_time]);
        title(hAx, sprintf('Aligned ECG (%.1f - %.1f s)', start_time, stop_time));
    end
    % Wait until the user closes the figure
    uiwait(hFig);
end

