param([string[]]$Templates = @('signal_measurements','wavelet_toolbox','statistics_lab','audio_toolbox','filter_toolbox','hrv_extended','eeg_bands','decomposition','spectrogram','figure_gallery','figure_3d','quality_mains','ecg_full','maths_lab','control_systems','hrv_short_term','ecg_clean','figure_ecg_overview'))
$exe = Join-Path $PSScriptRoot '..\target\release\fiduwave.exe'
foreach ($t in $Templates) {
    $sw = [Diagnostics.Stopwatch]::StartNew()
    $out = & $exe run $t sample-data\mitdb\100.hea 2>&1
    $sw.Stop()
    "== $t : $([math]::Round($sw.Elapsed.TotalSeconds, 1)) s"
    $out | Select-String -Pattern 'ok \[(\d{4,}|[1-9]\d{3})\.\d ms\]|FAILED|refused|error' | ForEach-Object { "   " + $_.Line.Trim() }
}
