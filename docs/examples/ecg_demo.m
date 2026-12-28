% Fiduwave demo script: the loaded recording is x (samples), t (seconds), fs (Hz).
[b, a] = butter(4, [0.5 40] / (fs / 2));
y = filtfilt(b, a, x);
% The threshold is half the typical beat height: the median of the largest value in each 2 s window.
% Half of max(y) would follow the single tallest beat or spike and miss smaller beats.
win = round(2 * fs);
blocks = reshape(y(1:win * floor(numel(y) / win)), win, []);
threshold = 0.5 * median(max(blocks));
[pks, locs] = findpeaks(y, 'MinPeakHeight', threshold, 'MinPeakDistance', round(0.3 * fs));
rr = diff(locs) / fs * 1000;
fprintf('%d beats, mean RR %.1f ms, RMSSD %.1f ms\n', numel(pks), mean(rr), sqrt(mean(diff(rr) .^ 2)));
figure;
subplot(3, 1, 1); plot(t, x); title('raw ECG'); ylabel(unit); xlim([0 10]);
subplot(3, 1, 2); plot(t, y, 'b'); hold on; plot(t(locs), pks, 'r.', 'MarkerSize', 10); title('filtered with R peaks'); xlim([0 10]);
subplot(3, 1, 3); plot(t(locs(2:end)), rr, 'k-'); title('RR intervals'); xlabel('time (s)'); ylabel('ms');
figure;
pwelch(y, hamming(4 * fs), 2 * fs, [], fs);
out.rmssd = sqrt(mean(diff(rr) .^ 2));
