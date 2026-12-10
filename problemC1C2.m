%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This function plots time domain and frequency domain analysis for Earth
% polar motion and change in length of day.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function problemC1C2(polarMotionData)
fs = 1; % One sample per day
window = blackmanharris(15642);
noverlap = length(window)/2;

[lengthOfDayPsd, fLod] = pwelch(polarMotionData.lengthOfDay, window, noverlap, [], fs);

polarMotion = sqrt(polarMotionData.xp.^2 + polarMotionData.yp.^2);
[polarMotionPsd, fPm] = pwelch(polarMotion, window, noverlap, [], fs);

% Plot Time Series
figure
subplot(2,1,1)
plot(polarMotionData.dataDatetime, polarMotionData.xp*1e3, 'r', 'DisplayName', 'x_p')
xlabel('Time')
ylabel('X Polar Motions [milliarc-sec]')
title('Polar Motion Components x_p and y_p since 1984')
legend('show', 'Location', 'Best')

subplot(2,1,2)
plot(polarMotionData.dataDatetime, polarMotionData.yp*1e3, 'b', 'DisplayName', 'y_p')
xlabel('Time')
ylabel('Y Polar Motions [milliarc-sec]')
legend('show', 'Location', 'Best')

figure
plot(polarMotionData.dataDatetime, polarMotionData.lengthOfDay*1e3, 'g', 'DisplayName', 'LOD')
xlabel('Time')
ylabel('Change in Length of Day [msec]')
title('Change in Length of Day since 1984')
legend('show', 'Location', 'Best')

% Plot PSD
figure
loglog(1./fLod, lengthOfDayPsd)
grid on
xlabel('Period [days]')
ylabel('Power [dB]')
title('PSD of Change in Length of Day Time Series')
grid on

figure
loglog(1./(fPm*365), polarMotionPsd)
grid on
xlabel('Period [years]')
ylabel('Power [dB]')
title('PSD of Polar Motion Time Series')

end